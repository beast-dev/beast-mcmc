/*
 * JumpPresenceProbability.java
 *
 * Copyright (c) 2002-2026 Alexei Drummond, Andrew Rambaut and Marc Suchard
 *
 * This file is part of BEAST.
 * See the NOTICE file distributed with this work for additional
 * information regarding copyright ownership and licensing.
 */

package dr.evomodel.treedatalikelihood.markovjumps;

import dr.evolution.alignment.PatternList;
import dr.evolution.datatype.DataType;
import dr.evolution.tree.NodeRef;
import dr.evolution.tree.Tree;
import dr.evomodel.branchratemodel.BranchRateModel;
import dr.evomodel.siteratemodel.SiteRateModel;
import dr.evomodel.substmodel.ColtEigenSystem;
import dr.evomodel.substmodel.ComplexColtEigenSystem;
import dr.evomodel.substmodel.EigenDecomposition;
import dr.evomodel.substmodel.EigenSystem;
import dr.evomodel.substmodel.FrequencyModel;
import dr.evomodel.substmodel.SubstitutionModel;
import dr.inference.loggers.LogColumn;
import dr.inference.loggers.Loggable;
import dr.inference.loggers.NumberColumn;

import java.util.Arrays;

/**
 * The posterior probability that a given state-to-state transition was used at least once anywhere on the
 * tree, conditional on the data and the current parameters:
 * <p/>
 * P(N_ij >= 1 | Y, Theta) = 1 - Ltilde_ij(Theta) / L(Theta),
 * <p/>
 * where L is the ordinary tree likelihood and Ltilde_ij is the SAME Felsenstein pruning with every branch
 * matrix exp(beta_b Q) replaced by exp(beta_b Qtilde), and Qtilde is the already-normalized Q with the single
 * off-diagonal entry (i,j) set to zero and every diagonal entry left unchanged.  Qtilde is then a
 * sub-generator whose row i sums to -q_ij, and exp(beta Qtilde)_ab is the probability of ending in b without
 * ever taking the i-to-j transition.  Deleting a rate must NOT renormalize the remainder, which is why the
 * generator is read out already normalized and only one entry is cleared.
 * <p/>
 * Because the latent jump count is a non-negative integer, {N_ij = 0} carries positive probability even
 * though {q_ij = 0} does not under a continuous shrinkage prior.  This makes the quantity usable as a point
 * null without any region of practical equivalence.  Averaging the column over the posterior sample
 * Rao-Blackwellizes the indicator that the sampled complete histories realize the transition; unlike that
 * indicator, this estimator resolves probabilities far below 1/M and is therefore able to support statements
 * about the ABSENCE of a route.
 * <p/>
 * With reportUnconditional, a second block of columns reports the same probability computed with every tip
 * vector set to all ones, which removes the data: P(N_ij >= 1 | Theta) rather than P(N_ij >= 1 | Y, Theta).
 * Note what this is and is not.  Averaged over a posterior chain it is the posterior-averaged unconditional
 * probability, NOT the prior-predictive; the prior-predictive is the same column averaged over a chain run
 * under the prior, with the data likelihood switched off.  Against that quantity the conditional column is an
 * honest point-null Bayes factor, since {N_ij = 0} has positive probability under both.  The extra block
 * shares the eigen-decomposition with the conditional one and so costs a second pruning pass, not a second
 * decomposition.
 * <p/>
 * Cost is one extra pruning pass per ordered pair per logged state: for a 49-state trait that is 2352 passes,
 * so this belongs on a logger with a coarse logEvery, not on the sampling path.
 *
 * @author Marc A. Suchard
 */
public class JumpPresenceProbability implements Loggable {

    public JumpPresenceProbability(String tag,
                                   Tree tree,
                                   PatternList patternList,
                                   SubstitutionModel substitutionModel,
                                   FrequencyModel rootFrequencyModel,
                                   BranchRateModel branchRateModel,
                                   SiteRateModel siteRateModel,
                                   int patternIndex,
                                   boolean reportUnconditional) {

        this.tag = tag;
        this.tree = tree;
        this.substitutionModel = substitutionModel;
        this.rootFrequencyModel = rootFrequencyModel;
        this.branchRateModel = branchRateModel;
        this.dataType = substitutionModel.getDataType();
        this.stateCount = dataType.getStateCount();

        if (rootFrequencyModel.getFrequencyCount() != stateCount) {
            throw new IllegalArgumentException("Root frequency model has " +
                    rootFrequencyModel.getFrequencyCount() + " states but the substitution model has " +
                    stateCount);
        }

        if (siteRateModel.getCategoryCount() != 1) {
            throw new IllegalArgumentException("jumpPresenceProbability requires a single site-rate category; " +
                    "found " + siteRateModel.getCategoryCount());
        }
        this.siteRate = siteRateModel.getRateForCategory(0);

        this.reportUnconditional = reportUnconditional;
        this.pairCount = stateCount * (stateCount - 1);
        this.values = new double[pairCount * (reportUnconditional ? 2 : 1)];

        // checkConditioning = false is required, not a performance choice.  Qtilde's leading eigenvalue is a
        // small NEGATIVE number, approximately -pi_i q_ij, and ColtEigenSystem.decomposeMatrix zeroes any
        // eigenvalue of magnitude below 1e-10 when conditioning is checked.  That clamp would silently return
        // P(no jump) = 1 exactly for the most strongly shrunk rates, reinstating the very floor this estimator
        // exists to remove.
        this.eigenSystem = new ComplexColtEigenSystem(stateCount, false,
                ColtEigenSystem.defaultMaxConditionNumber, ColtEigenSystem.defaultMaxIterations);

        this.q = new double[stateCount * stateCount];
        this.qMatrix = new double[stateCount][stateCount];
        this.partials = new double[tree.getNodeCount()][stateCount];
        this.scratch = new double[stateCount];
        this.work = new double[stateCount];
        this.work2 = new double[stateCount];

        setUpTipPartials(patternList, patternIndex);

        if (reportUnconditional) {
            // Taking every tip vector to be all ones removes the data: the pruning then returns
            // P(N_ij = 0 | Theta) rather than P(N_ij = 0 | Y, Theta), and its denominator is one exactly.
            onesTipPartials = new double[tree.getNodeCount()][];
            for (int i = 0; i < tree.getExternalNodeCount(); ++i) {
                double[] p = new double[stateCount];
                Arrays.fill(p, 1.0);
                onesTipPartials[tree.getExternalNode(i).getNumber()] = p;
            }
        }
    }

    /**
     * Tip partials honoring ambiguity, exactly as useAmbiguities="true" does: one for every state the observed
     * value admits.  DataType.getStateSet returns a cached, shared, mutable array, so its contents are copied.
     */
    private void setUpTipPartials(PatternList patternList, int patternIndex) {

        if (patternList.areUncertain()) {
            throw new IllegalArgumentException("jumpPresenceProbability does not support uncertain tip " +
                    "patterns; the deleted-rate likelihood would then condition on different tip data than " +
                    "the likelihood it is divided by");
        }

        tipPartials = new double[tree.getNodeCount()][];

        for (int i = 0; i < tree.getExternalNodeCount(); ++i) {
            NodeRef node = tree.getExternalNode(i);
            String id = tree.getNodeTaxon(node).getId();
            int taxonIndex = patternList.getTaxonIndex(id);
            if (taxonIndex < 0) {
                throw new IllegalArgumentException("Taxon '" + id + "' is not in the pattern list");
            }

            int state = patternList.getPatternState(taxonIndex, patternIndex);
            boolean[] stateSet = dataType.getStateSet(state);

            double[] p = new double[stateCount];
            for (int j = 0; j < stateCount; ++j) {
                p[j] = stateSet[j] ? 1.0 : 0.0;
            }
            tipPartials[node.getNumber()] = p;
        }
    }

    @Override
    public LogColumn[] getColumns() {

        if (columns == null) {
            columns = new LogColumn[pairCount * (reportUnconditional ? 2 : 1) + 1];

            int index = 0;
            for (int i = 0; i < stateCount; ++i) {
                for (int j = 0; j < stateCount; ++j) {
                    if (i == j) continue;
                    // State codes may themselves contain underscores, so the separator has to be one
                    // that cannot occur inside a code if the column name is to be parsed back.
                    String pair = dataType.getCode(i) + "->" + dataType.getCode(j) + "]";
                    columns[index] = new PresenceColumn(tag + ".P[" + pair, index);
                    if (reportUnconditional) {
                        columns[pairCount + index] =
                                new PresenceColumn(tag + ".U[" + pair, pairCount + index);
                    }
                    ++index;
                }
            }

            // The denominator, by the same code path, so it can be checked against the BEAGLE likelihood.
            columns[columns.length - 1] = new NumberColumn(tag + ".logL") {
                @Override
                public double getDoubleValue() {
                    computeIfNeeded();
                    return baseLogLikelihood;
                }
            };
        }

        return columns;
    }

    private class PresenceColumn extends NumberColumn {

        private final int index;

        PresenceColumn(String label, int index) {
            super(label);
            this.index = index;
        }

        @Override
        public double getDoubleValue() {
            // MCLogger evaluates the columns of one row in ascending index order, so column 0 marks the row
            // stale and the whole sweep runs once per logged state rather than once per column.
            if (index == 0) {
                valuesKnown = false;
            }
            computeIfNeeded();
            return values[index];
        }
    }

    private void computeIfNeeded() {
        if (!valuesKnown) {
            computeAllPairs();
            valuesKnown = true;
        }
    }

    private void computeAllPairs() {

        substitutionModel.getInfinitesimalMatrix(q);    // already normalized

        baseLogLikelihood = logLikelihood(decompose(-1, -1), tipPartials);

        // One exactly, in exact arithmetic; computed the same way so that any scaling error cancels in the
        // ratio instead of surfacing as a probability outside [0, 1].
        double unconditionalBase = reportUnconditional
                ? logLikelihood(decompose(-1, -1), onesTipPartials)
                : 0.0;

        int index = 0;
        for (int i = 0; i < stateCount; ++i) {
            for (int j = 0; j < stateCount; ++j) {
                if (i == j) continue;

                // The eigen-decomposition is the expensive part and both answers share it.
                EigenDecomposition deleted = decompose(i, j);

                values[index] = presence(logLikelihood(deleted, tipPartials), baseLogLikelihood);
                if (reportUnconditional) {
                    values[pairCount + index] =
                            presence(logLikelihood(deleted, onesTipPartials), unconditionalBase);
                }
                ++index;
            }
        }
    }

    private static double presence(double logDeleted, double logBase) {
        // expm1 rather than 1 - exp: the deep tail has logLtilde - logL of order 1e-11, where
        // 1 - exp(d) cancels catastrophically.  The accuracy of the difference itself still floors
        // the resolution at roughly 1e-11, since each log likelihood is only good to ~1e-12 absolute.
        double probability = -Math.expm1(logDeleted - logBase);

        // Ltilde <= L always, so any excursion outside [0,1] is round-off.
        if (probability < 0.0) probability = 0.0;
        if (probability > 1.0) probability = 1.0;
        return probability;
    }

    /**
     * Eigen-decompose Q with the (deleteFrom, deleteTo) off-diagonal entry cleared and the diagonal untouched.
     * Pass (-1, -1) for the undeleted generator.
     */
    private EigenDecomposition decompose(int deleteFrom, int deleteTo) {

        for (int i = 0; i < stateCount; ++i) {
            System.arraycopy(q, i * stateCount, qMatrix[i], 0, stateCount);
        }

        if (deleteFrom >= 0) {
            qMatrix[deleteFrom][deleteTo] = 0.0;
        }

        return eigenSystem.decomposeMatrix(qMatrix);
    }

    private double logLikelihood(EigenDecomposition eigen, double[][] tips) {

        if (eigen == null) {
            return Double.NaN;
        }

        logScale = 0.0;
        peel(tree.getRoot(), eigen, tips);

        double[] frequencies = rootFrequencyModel.getFrequencies();
        double[] rootPartials = partials[tree.getRoot().getNumber()];

        double sum = 0.0;
        for (int s = 0; s < stateCount; ++s) {
            sum += frequencies[s] * rootPartials[s];
        }

        return Math.log(sum) + logScale;
    }

    private void peel(NodeRef node, EigenDecomposition eigen, double[][] tips) {

        final int number = node.getNumber();

        if (tree.isExternal(node)) {
            System.arraycopy(tips[number], 0, partials[number], 0, stateCount);
            return;
        }

        double[] f = partials[number];
        Arrays.fill(f, 1.0);

        for (int c = 0; c < tree.getChildCount(node); ++c) {

            NodeRef child = tree.getChild(node, c);
            peel(child, eigen, tips);

            double branchLength = siteRate * branchRateModel.getBranchRate(tree, child)
                    * tree.getBranchLength(child);

            propagate(partials[child.getNumber()], branchLength, eigen, scratch);

            for (int s = 0; s < stateCount; ++s) {
                f[s] *= scratch[s];
            }
        }

        double max = 0.0;
        for (int s = 0; s < stateCount; ++s) {
            if (f[s] > max) max = f[s];
        }
        if (max > 0.0) {
            for (int s = 0; s < stateCount; ++s) {
                f[s] /= max;
            }
            logScale += Math.log(max);
        }
    }

    /**
     * out = exp(distance * Q) in, without ever forming the transition matrix.
     * <p/>
     * exp(tQ) = Evec exp(tD) Ievc, where D is block diagonal with the real eigenvalues in 1x1 blocks and each
     * complex conjugate pair lambda +/- i mu in a 2x2 block.  Applying that to a vector costs 2n^2 rather than
     * the 2n^3 of materializing the matrix, which is what makes a pass per pair affordable.  The block
     * arithmetic mirrors ComplexSubstitutionModel.getTransitionProbabilities.
     */
    private void propagate(double[] in, double distance, EigenDecomposition eigen, double[] out) {

        final double[] evec = eigen.getEigenVectors();
        final double[] eval = eigen.getEigenValues();       // real parts, then imaginary parts
        final double[] ievc = eigen.getInverseEigenVectors();

        for (int k = 0; k < stateCount; ++k) {
            double sum = 0.0;
            for (int j = 0; j < stateCount; ++j) {
                sum += ievc[k * stateCount + j] * in[j];
            }
            work[k] = sum;
        }

        for (int k = 0; k < stateCount; ) {
            double imaginary = eval[stateCount + k];
            if (imaginary == 0.0) {
                work2[k] = Math.exp(distance * eval[k]) * work[k];
                ++k;
            } else {
                final int k2 = k + 1;
                final double scale = Math.exp(distance * eval[k]);
                final double cos = scale * Math.cos(distance * imaginary);
                final double sin = scale * Math.sin(distance * imaginary);
                work2[k] = cos * work[k] + sin * work[k2];
                work2[k2] = cos * work[k2] - sin * work[k];
                k += 2;
            }
        }

        for (int i = 0; i < stateCount; ++i) {
            double sum = 0.0;
            for (int k = 0; k < stateCount; ++k) {
                sum += evec[i * stateCount + k] * work2[k];
            }
            out[i] = sum > 0.0 ? sum : 0.0;     // partials are probabilities; clamp round-off
        }
    }

    private final String tag;
    private final Tree tree;
    private final SubstitutionModel substitutionModel;
    private final FrequencyModel rootFrequencyModel;
    private final BranchRateModel branchRateModel;
    private final DataType dataType;
    private final EigenSystem eigenSystem;
    private final int stateCount;
    private final int pairCount;
    private final double siteRate;
    private final boolean reportUnconditional;

    private final double[] q;
    private final double[][] qMatrix;
    private final double[][] partials;
    private final double[] scratch;
    private final double[] work;
    private final double[] work2;
    private final double[] values;

    private double[][] tipPartials;
    private double[][] onesTipPartials;
    private LogColumn[] columns = null;
    private boolean valuesKnown = false;
    private double baseLogLikelihood;
    private double logScale;
}
