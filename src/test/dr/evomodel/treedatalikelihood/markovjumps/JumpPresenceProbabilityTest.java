/*
 * JumpPresenceProbabilityTest.java
 *
 * Copyright (c) 2002-2026 Alexei Drummond, Andrew Rambaut and Marc Suchard
 *
 * This file is part of BEAST.
 * See the NOTICE file distributed with this work for additional
 * information regarding copyright ownership and licensing.
 */

package test.dr.evomodel.treedatalikelihood.markovjumps;

import dr.evolution.alignment.SimpleSiteList;
import dr.evolution.datatype.GeneralDataType;
import dr.evolution.io.NewickImporter;
import dr.evolution.tree.Tree;
import dr.evolution.util.Taxa;
import dr.evomodel.branchratemodel.BranchRateModel;
import dr.evomodel.branchratemodel.StrictClockBranchRates;
import dr.evomodel.siteratemodel.GammaSiteRateModel;
import dr.evomodel.substmodel.ComplexSubstitutionModel;
import dr.evomodel.substmodel.FrequencyModel;
import dr.evomodel.tree.DefaultTreeModel;
import dr.evomodel.tree.TreeModel;
import dr.evomodel.treedatalikelihood.markovjumps.JumpPresenceProbability;
import dr.inference.loggers.LogColumn;
import dr.inference.loggers.NumberColumn;
import dr.inference.model.Parameter;
import test.dr.math.MathTestCase;

/**
 * Pins the killed-process identity behind JumpPresenceProbability against closed form.
 * <p/>
 * Two states and a two-tip tree is the smallest case in which P(N_ij = 0 | Y, Theta) has an elementary
 * expression, and it is a sharp case: deleting 0->1 makes state 0 absorbing-into-death, so a chain sitting
 * at 0 can only survive by never moving at all, and exp(t Qtilde)_01 is exactly zero.  If the deleted-rate
 * generator were built by repairing the diagonal -- the natural mistake, and what every SubstitutionModel in
 * the tree does via makeValid -- it would be a proper generator instead of a sub-generator, every survival
 * probability would be one, and the unconditional columns would collapse to zero.  testDiagonalIsNotRepaired
 * guards that directly.
 *
 * @author Marc A. Suchard
 */
public class JumpPresenceProbabilityTest extends MathTestCase {

    private static final double TOLERANCE = 1e-10;

    private static final double CLOCK = 2.0;
    private static final double T1 = 0.5;
    private static final double T2 = 1.5;
    private static final double PI0 = 0.25;
    private static final double PI1 = 0.75;

    private JumpPresenceProbability jumpPresence;
    private TreeModel treeModel;
    private SimpleSiteList patterns;
    private ComplexSubstitutionModel substitutionModel;
    private FrequencyModel rootFrequencies;
    private BranchRateModel branchRateModel;
    private GammaSiteRateModel siteRateModel;

    private double a;           // normalized q_01
    private double b;           // normalized q_10
    private double beta1;       // tip t1, observed in state 0
    private double beta2;       // tip t2, observed in state 1

    public void setUp() throws Exception {
        super.setUp();

        GeneralDataType dataType = new GeneralDataType(new String[]{"A", "B"});

        Tree tree = new NewickImporter("(t1:" + T1 + ",t2:" + T2 + ");").importTree(null);
        treeModel = new DefaultTreeModel("treeModel", tree);

        Taxa taxa = new Taxa();
        for (int i = 0; i < treeModel.getExternalNodeCount(); ++i) {
            taxa.addTaxon(treeModel.getNodeTaxon(treeModel.getExternalNode(i)));
        }

        patterns = new SimpleSiteList(dataType, taxa);
        int[] pattern = new int[taxa.getTaxonCount()];
        for (int i = 0; i < taxa.getTaxonCount(); ++i) {
            pattern[i] = taxa.getTaxon(i).getId().equals("t1") ? 0 : 1;     // t1 is A, t2 is B
        }
        patterns.addPattern(pattern);

        // ComplexSubstitutionModel reads its rate vector as the upper triangle row-major followed by the
        // lower triangle column-major; for two states that is q_01 then q_10.
        Parameter rates = new Parameter.Default(new double[]{1.0, 3.0});
        FrequencyModel modelFrequencies =
                new FrequencyModel(dataType, new Parameter.Default(new double[]{0.5, 0.5}));
        substitutionModel =
                new ComplexSubstitutionModel("model", dataType, modelFrequencies, rates);

        rootFrequencies =
                new FrequencyModel(dataType, new Parameter.Default(new double[]{PI0, PI1}));
        branchRateModel = new StrictClockBranchRates(new Parameter.Default(1, CLOCK));
        siteRateModel = new GammaSiteRateModel("siteModel");
        siteRateModel.setSubstitutionModel(substitutionModel);

        jumpPresence = new JumpPresenceProbability("jp", treeModel, patterns, substitutionModel,
                rootFrequencies, branchRateModel, siteRateModel, 0, true, null, 0);

        // Read the generator and the site rate back rather than reconstructing them, so that the test pins
        // the killed-process identity and the pruning and not the normalization convention.
        double[] q = new double[4];
        substitutionModel.getInfinitesimalMatrix(q);
        a = q[1];
        b = q[2];
        assertTrue("the closed forms below divide by (b - a)", Math.abs(b - a) > 1e-6);

        double siteRate = siteRateModel.getRateForCategory(0);
        beta1 = siteRate * CLOCK * T1;
        beta2 = siteRate * CLOCK * T2;
    }

    // ---------------------------------------------------------------- closed forms

    /** exp(beta Q)_{rc} for Q = [[-a, a], [b, -b]]. */
    private double p(int r, int c, double beta) {
        final double s = a + b;
        final double e = Math.exp(-s * beta);
        if (r == 0) {
            return (c == 0) ? (b + a * e) / s : a * (1.0 - e) / s;
        }
        return (c == 0) ? b * (1.0 - e) / s : (a + b * e) / s;
    }

    /**
     * exp(beta Qtilde)_{rc} with 0->1 deleted, Qtilde = [[-a, 0], [b, -b]].  From state 0 the only exit is
     * the forbidden one, so survival means never moving; from state 1 the chain may fall to 0 once and must
     * then stay there.
     */
    private double pDelete01(int r, int c, double beta) {
        if (r == 0) {
            return (c == 0) ? Math.exp(-a * beta) : 0.0;
        }
        return (c == 1) ? Math.exp(-b * beta)
                : b * (Math.exp(-a * beta) - Math.exp(-b * beta)) / (b - a);
    }

    /** exp(beta Qtilde)_{rc} with 1->0 deleted, Qtilde = [[-a, a], [0, -b]]. */
    private double pDelete10(int r, int c, double beta) {
        if (r == 1) {
            return (c == 1) ? Math.exp(-b * beta) : 0.0;
        }
        return (c == 0) ? Math.exp(-a * beta)
                : a * (Math.exp(-a * beta) - Math.exp(-b * beta)) / (b - a);
    }

    private double[] frequencies() {
        return new double[]{PI0, PI1};
    }

    private double[] values() {
        LogColumn[] columns = jumpPresence.getColumns();
        double[] values = new double[columns.length];
        for (int i = 0; i < columns.length; ++i) {       // ascending, as MCLogger evaluates them
            values[i] = ((NumberColumn) columns[i]).getDoubleValue();
        }
        return values;
    }

    // ---------------------------------------------------------------- tests

    public void testColumnLayout() {
        LogColumn[] columns = jumpPresence.getColumns();
        assertEquals(5, columns.length);
        assertEquals("jp.P[A->B]", columns[0].getLabel());
        assertEquals("jp.P[B->A]", columns[1].getLabel());
        assertEquals("jp.U[A->B]", columns[2].getLabel());
        assertEquals("jp.U[B->A]", columns[3].getLabel());
        assertEquals("jp.logL", columns[4].getLabel());
    }

    /** The denominator the logger reports is the ordinary two-tip tree likelihood. */
    public void testDenominator() {
        double[] pi = frequencies();
        double likelihood = 0.0;
        for (int r = 0; r < 2; ++r) {
            likelihood += pi[r] * p(r, 0, beta1) * p(r, 1, beta2);
        }
        assertEquals(Math.log(likelihood), values()[4], TOLERANCE);
    }

    /** P(N_ij >= 1 | Y, Theta) = 1 - Ltilde_ij / L. */
    public void testConditionalProbabilities() {
        double[] pi = frequencies();
        double likelihood = 0.0, deleted01 = 0.0, deleted10 = 0.0;
        for (int r = 0; r < 2; ++r) {
            likelihood += pi[r] * p(r, 0, beta1) * p(r, 1, beta2);
            deleted01 += pi[r] * pDelete01(r, 0, beta1) * pDelete01(r, 1, beta2);
            deleted10 += pi[r] * pDelete10(r, 0, beta1) * pDelete10(r, 1, beta2);
        }

        double[] values = values();
        assertEquals(1.0 - deleted01 / likelihood, values[0], TOLERANCE);
        assertEquals(1.0 - deleted10 / likelihood, values[1], TOLERANCE);
    }

    /**
     * With the tips unconstrained the denominator is one and the numerator is a product of survival
     * probabilities, so P(N_ij >= 1 | Theta) is available without any reference to the data.
     */
    public void testUnconditionalProbabilities() {
        double[] pi = frequencies();
        double survived01 = 0.0, survived10 = 0.0;
        for (int r = 0; r < 2; ++r) {
            survived01 += pi[r]
                    * (pDelete01(r, 0, beta1) + pDelete01(r, 1, beta1))
                    * (pDelete01(r, 0, beta2) + pDelete01(r, 1, beta2));
            survived10 += pi[r]
                    * (pDelete10(r, 0, beta1) + pDelete10(r, 1, beta1))
                    * (pDelete10(r, 0, beta2) + pDelete10(r, 1, beta2));
        }

        double[] values = values();
        assertEquals(1.0 - survived01, values[2], TOLERANCE);
        assertEquals(1.0 - survived10, values[3], TOLERANCE);
    }

    /**
     * A repaired diagonal would make the deleted-rate generator stochastic, so exp(beta Qtilde) would
     * preserve the all-ones vector and every unconditional probability would be identically zero.  They are
     * not, and the conditional probability for a transition the data demand is not one either.
     */
    /**
     * The shortlist ranks by a derivative of the likelihood OF THE DATA, so it needs a gradient and has
     * nothing to offer the unconditional column.  Both are constructor-time errors rather than silently
     * degraded output.
     */
    public void testShortlistGuards() {

        try {
            new JumpPresenceProbability("jp", treeModel, patterns, substitutionModel,
                    rootFrequencies, branchRateModel, siteRateModel, 0, false, null, 1);
            fail("a shortlist with no gradient should be rejected");
        } catch (IllegalArgumentException expected) {
            // the message names the gradient
            assertTrue(expected.getMessage(), expected.getMessage().contains("gradient"));
        }

        try {
            new JumpPresenceProbability("jp", treeModel, patterns, substitutionModel,
                    rootFrequencies, branchRateModel, siteRateModel, 0, true, null, 1);
            fail("a shortlist alongside reportUnconditional should be rejected");
        } catch (IllegalArgumentException expected) {
            assertTrue(expected.getMessage(), expected.getMessage().contains("gradient"));
        }
    }

    public void testDiagonalIsNotRepaired() {
        double[] values = values();
        assertTrue("unconditional probabilities collapsed to zero: the sub-generator was made proper",
                values[2] > 1e-3 && values[3] > 1e-3);
        for (double value : values) {
            assertFalse("probability is not finite", Double.isNaN(value) || Double.isInfinite(value));
        }
        for (int i = 0; i < 4; ++i) {
            assertTrue("probability outside [0, 1]", values[i] >= 0.0 && values[i] <= 1.0);
        }
    }
}
