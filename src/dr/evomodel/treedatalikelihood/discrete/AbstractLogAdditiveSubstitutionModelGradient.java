/*
 * AbstractLogAdditiveSubstitutionModelGradient.java
 *
 * Copyright © 2002-2024 the BEAST Development Team
 * http://beast.community/about
 *
 * This file is part of BEAST.
 * See the NOTICE file distributed with this work for additional
 * information regarding copyright ownership and licensing.
 *
 * BEAST is free software; you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as
 * published by the Free Software Foundation; either version 2
 * of the License, or (at your option) any later version.
 *
 *  BEAST is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with BEAST; if not, write to the
 * Free Software Foundation, Inc., 51 Franklin St, Fifth Floor,
 * Boston, MA  02110-1301  USA
 *
 */

package dr.evomodel.treedatalikelihood.discrete;

import dr.evolution.tree.Tree;
import dr.evolution.tree.TreeTrait;
import dr.evomodel.branchmodel.BranchModel;
import dr.evomodel.substmodel.*;
import dr.evomodel.treedatalikelihood.GradientDataLikelihoodDelegate;
import dr.evomodel.treedatalikelihood.TreeDataLikelihood;
import dr.inference.hmc.GradientWrtParameterProvider;
import dr.inference.loggers.Loggable;
import dr.inference.model.Likelihood;
import dr.inference.model.Model;
import dr.inference.model.ModelListener;
import dr.util.Citable;
import dr.util.Citation;
import dr.util.Transform;
import dr.xml.Reportable;

import java.util.ArrayList;
import java.util.List;
import java.util.HashMap;
import java.util.Map;
import java.util.logging.Logger;

/**
 * @author Marc A. Suchard
 */

public abstract class AbstractLogAdditiveSubstitutionModelGradient implements
        GradientWrtParameterProvider, ModelListener, Reportable, Loggable, Citable {

    protected final TreeDataLikelihood treeDataLikelihood;
    protected final TreeTrait treeTraitProvider;
    protected final Tree tree;
    protected final BranchModel branchModel;
    private final SubstitutionModelGradientTraitFactory.Context crossProductTraitContext;

    protected final ComplexSubstitutionModel substitutionModel;
    protected final int stateCount;
    protected final List<Integer> crossProductAccumulationMap;
    protected final boolean scaleRatesByFrequencies;

    private final ApproximationMode mode;

    public enum ApproximationMode {

        EXACT_SPECTRAL("exactSpectral") {
            @Override
            String getInfo() {
                return "an exact adjoint";
            }

            @Override
            CorrectionTermCache createCache(SubstitutionModel model, List<Integer> accumulateMap) {
                return null;
            }

            @Override
            void emptyCache(CorrectionTermCache cache) {

            }

            @Override
            double computeCorrection(int i, int j, double[] crossProducts, int stateCount, CorrectionTermCache correctionTermCache) {
                return 0;
            }
        },
        FIRST_ORDER("firstOrder") {
            @Override
            public String getInfo() {
                return "a first-order approximation";
            }

            @Override
            CorrectionTermCache createCache(SubstitutionModel model,
                                            List<Integer> accumulateMap) { return null; }

            @Override
            void emptyCache(CorrectionTermCache cache) { }

            @Override
            double computeCorrection(int i, int j, double[] crossProducts, int stateCount,
                                     CorrectionTermCache correctionTermCache) {
                return 0.0;
            }
        },
        AFFINE_CORRECTED("affineCorrected") {
            @Override
            public String getInfo() {
                return "an affine-corrected approximation";
            }

            @Override
            CorrectionTermCache createCache(SubstitutionModel model,
                                            List<Integer> accumulateMap) {
                if (accumulateMap.size() > 1) {
                    throw new RuntimeException("Not yet implemented");
                }
                return new CorrectionTermCache(model);
            }

            @Override
            void emptyCache(CorrectionTermCache cache) {
                cache.clear();
            }

            @Override
            double computeCorrection(int i, int j, double[] crossProducts, int stateCount,
                                     CorrectionTermCache correctionTermCache) {

                double[] affineMatrix = correctionTermCache.getAffineMatrix(i, j);

                double correction = 0.0;
                for (int m = 0; m < stateCount; ++m) {
                    for (int n = 0; n < stateCount; ++n) {
                        correction += crossProducts[m * stateCount + n] *
                                affineMatrix[m * stateCount + n];
                    }
                }

                return correction;
            }

        };

        ApproximationMode(String label) {
            this.label = label;
        }

        abstract String getInfo();

        abstract CorrectionTermCache createCache(SubstitutionModel model, List<Integer> accumulateMap);

        abstract void emptyCache(CorrectionTermCache cache);

        abstract double computeCorrection(int i, int j, double[] crossProducts, int stateCount,
                                          CorrectionTermCache correctionTermCache);

        public String getLabel() {
            return label;
        }

        private final String label;

        public static ApproximationMode factory(String label) {
            for (ApproximationMode mode : ApproximationMode.values()) {
                if (mode.getLabel().equalsIgnoreCase(label)) {
                    return mode;
                }
            }
            throw new IllegalArgumentException("Unknown approximation mode");
        }
    }

    public AbstractLogAdditiveSubstitutionModelGradient(String traitName,
                                                        TreeDataLikelihood treeDataLikelihood,
                                                        GradientDataLikelihoodDelegate likelihoodDelegate,
                                                        ComplexSubstitutionModel substitutionModel,
                                                        ApproximationMode mode) {
        this(traitName, treeDataLikelihood, likelihoodDelegate, substitutionModel, mode, false);
    }

    public AbstractLogAdditiveSubstitutionModelGradient(String traitName,
                                                        TreeDataLikelihood treeDataLikelihood,
                                                        GradientDataLikelihoodDelegate likelihoodDelegate,
                                                        ComplexSubstitutionModel substitutionModel,
                                                        ApproximationMode mode,
                                                        boolean forceAllReal) {
        this.treeDataLikelihood = treeDataLikelihood;
        this.tree = treeDataLikelihood.getTree();
        this.branchModel = likelihoodDelegate.getBranchModel();
        this.substitutionModel = substitutionModel;
        this.scaleRatesByFrequencies = substitutionModel.getScaleRatesByFrequencies();
        this.stateCount = substitutionModel.getDataType().getStateCount();
        this.crossProductAccumulationMap = createCrossProductAccumulationMap(likelihoodDelegate.getBranchModel(),
                substitutionModel);
        this.mode = mode;
        this.correctionTermCache = mode.createCache(substitutionModel, crossProductAccumulationMap);

        this.crossProductTraitContext = SubstitutionModelGradientTraitFactory.create(traitName,
                treeDataLikelihood,
                likelihoodDelegate,
                substitutionModel.getDataType().getStateCount(),
                mode == ApproximationMode.EXACT_SPECTRAL,
                forceAllReal,
                mode.getInfo());

        treeTraitProvider = crossProductTraitContext.getTreeTrait();
        assert (treeTraitProvider != null);

        this.branchModel.addModelListener(this);
        this.substitutionModel.addModelListener(this);
        
        Logger.getLogger("dr.evomodel.treedatalikelihood.discrete").info(
                "Gradient wrt " + traitName + " using " + crossProductTraitContext.getInfo());
    }

    protected int[][] makeAsymmetricMap() {
        int[][] map = new int[stateCount * (stateCount - 1)][];

        int k = 0;
        for (int i = 0; i < stateCount; ++i) {
            for (int j = i + 1; j < stateCount; ++j) {
                map[k++] = new int[]{i, j};
            }
        }

        for (int j = 0; j < stateCount; ++j) {
            for (int i = j + 1; i < stateCount; ++i) {
                map[k++] = new int[]{i, j};
            }
        }

        return map;
    }

    protected double preProcessNormalization(double[] differentials, double[] generator,
                                             boolean normalize) {
        double total = 0.0;
        if (normalize) {
            for (int i = 0; i < stateCount; ++i) {
                for (int j = 0; j < stateCount; ++j) {
                    final int ij = i * stateCount + j;
                    total += differentials[ij] * generator[ij];
                }
            }
        }
        return total;
    }
    abstract double processSingleGradientDimension(int dim,
                                                   double[] differentials, double[] generator, double[] pi,
                                                   boolean normalize, double normalizationConstant, double rateScalar,
                                                   Transform transform, boolean scaleByFrequencies);

    @Override
    public double[] getGradientLogDensity() {

        long startTime;
        if (COUNT_TOTAL_OPERATIONS) {
            startTime = System.nanoTime();
        }

        crossProductTraitContext.prepareEvaluation();

        double[] crossProducts = (double[]) treeTraitProvider.getTrait(tree, null);
        double[] generator = new double[crossProducts.length];

        accumulateAcrossSubstitutionModelInstances(crossProducts);

        substitutionModel.getInfinitesimalMatrix(generator);

        double[] pi = substitutionModel.getNormalizationFrequencies();
        boolean normalize = substitutionModel.getNormalization();

        Transform transform = (substitutionModel instanceof LogRateSubstitutionModel) ?
                ((LogRateSubstitutionModel) substitutionModel).getTransform() : null;

        double rateScalar = normalize && transform != null ? 1 / substitutionModel.setupMatrix() : 0.0;

        double normalizationConstant = preProcessNormalization(crossProducts, generator,
                substitutionModel.getNormalization());

        final double[] gradient = new double[getParameter().getDimension()];
        for (int i = 0; i < getParameter().getDimension(); ++i) {
            gradient[i] = processSingleGradientDimension(i, crossProducts, generator, pi,
                    normalize, normalizationConstant, rateScalar, transform, scaleRatesByFrequencies);
        }

        if (COUNT_TOTAL_OPERATIONS) {
            ++gradientCount;
            long endTime = System.nanoTime();
            totalGradientTime += (endTime - startTime) / 1000000;
        }

        return gradient;
    }

    /**
     * The raw cross-product accumulation, d logL / d Q_ab for every entry of the normalized generator, from a
     * single pre- plus post-order traversal.  getGradientLogDensity turns this into a gradient with respect to
     * a parameter by the chain rule, which for a proper generator pairs entry (i,j) with the diagonal repair
     * (i,i) and, under normalization, with the normalizer's own derivative.  A caller that perturbs one
     * off-diagonal entry alone, holding the diagonal fixed, wants the unpaired entry instead, so the array is
     * exposed as it stands rather than through processSingleGradientDimension.
     */
    /**
     * The model the cross-products are taken over, so that a caller combining them with a generator of
     * its own can check the two are the same object.
     */
    public ComplexSubstitutionModel getSubstitutionModel() {
        return substitutionModel;
    }

    /**
     * How the cross-products were assembled, so that a caller whose use of them depends on their being
     * the exact derivative can check.
     */
    public ApproximationMode getApproximationMode() {
        return mode;
    }

    public double[] getCrossProducts() {
        crossProductTraitContext.prepareEvaluation();
        double[] crossProducts = (double[]) treeTraitProvider.getTrait(tree, null);
        accumulateAcrossSubstitutionModelInstances(crossProducts);
        return crossProducts;
    }

    double correction(int i, int j, double[] crossProducts) {
        return mode.computeCorrection(i, j, crossProducts, stateCount, correctionTermCache);
    }

    private void accumulateAcrossSubstitutionModelInstances(double[] crossProducts) {
        final int length = stateCount * stateCount;

        int firstModel = crossProductAccumulationMap.get(0);
        if (firstModel > 0) {
            // Copy first set of entries
            System.arraycopy(
                    crossProducts, firstModel * length,
                    crossProducts, 0, length);
        }

        for (int i = 1; i < crossProductAccumulationMap.size(); ++i) {
            int nextModel = crossProductAccumulationMap.get(i);
            for (int j = 0; j < length; ++j) {
                crossProducts[j] += crossProducts[nextModel * length + j];
            }
        }
    }

    private List<Integer> createCrossProductAccumulationMap(BranchModel branchModel,
                                                            ComplexSubstitutionModel substitutionModel) {

        List<SubstitutionModel> substitutionModels = branchModel.getSubstitutionModels();
        List<Integer> map = new ArrayList<>();
        
        for (int i = 0; i < substitutionModels.size(); ++i) {
            if (substitutionModel == substitutionModels.get(i)) {
                map.add(i);
            }
        }

        return map;
    }

    @Override
    public Likelihood getLikelihood() {
        return treeDataLikelihood;
    }

    @Override
    public int getDimension() {
        return getParameter().getDimension();
    }

    @Override
    public String getReport() {

        StringBuilder sb = new StringBuilder();

        String message = GradientWrtParameterProvider.getReportAndCheckForError(this, 0.0, Double.POSITIVE_INFINITY, getReportTolerance());
        sb.append(message);

        if (COUNT_TOTAL_OPERATIONS) {
            sb.append("\n\tgetCrossProductGradientCount = ").append(gradientCount);
            sb.append("\n\taverageGradientTime = ");
            if (gradientCount > 0) {
                sb.append(totalGradientTime / gradientCount);
            } else {
                sb.append("NA");
            }
            sb.append("\n");
        }

        return  sb.toString();
    }


    Double getReportTolerance() {
        return mode == ApproximationMode.EXACT_SPECTRAL ? 1E-4 : null;
    }

    @SuppressWarnings("unused")
    protected void handleModelChangedEvent(Model model, Object object, int index) {
        if (model == branchModel) {
            throw new RuntimeException("Not yet implemented");
        } else if (model == substitutionModel) {
            mode.emptyCache(correctionTermCache);
        } else {
            throw new RuntimeException("Unknown model");
        }
    }

    public void modelChangedEvent(Model model, Object object, int index) {

    }

    public void modelRestored(Model model) {

    }

    static class CorrectionTermCache {

        private final SubstitutionModel model;
        private final Map<Integer, double[]> map;
        private final int stateCount;
        private double[] qQPlus;

        CorrectionTermCache(SubstitutionModel model) {
            this.model = model;
            this.map = new HashMap<>();
            this.stateCount = model.getDataType().getStateCount();
            this.qQPlus = null;
        }

        private int index12(int i, int j) {
            return i * stateCount + j;
        }

        private double[] getQQPlus() {
            if (qQPlus == null) {
                EigenDecomposition ed = model.getEigenDecomposition();
                qQPlus = DifferentiableSubstitutionModelUtil.getQQPlus(ed.getEigenVectors(),
                        ed.getInverseEigenVectors(), ed.getEigenValues(), stateCount);
            }
            return qQPlus;
        }

        double[] getAffineMatrix(int i, int j) {

            double[] affineMatrix = map.get(i * stateCount + j);

            if (affineMatrix == null) {

                affineMatrix = new double[stateCount * stateCount]; // TODO there are only stateCount unique values

                double[] qQPlus = getQQPlus();

                for (int m = 0; m < stateCount; ++m) {
                    for (int n = 0; n < stateCount; n++) {
                        affineMatrix[index12(m, n)] = (m == i) ?
                                (qQPlus[index12(m, i)] - 1.0) * qQPlus[index12(j, n)] :
                                qQPlus[index12(m, i)] * qQPlus[index12(j, n)];
                    }
                }

                map.put(i * stateCount + j, affineMatrix);
            }

            return affineMatrix;
        }

        public void clear() {
            map.clear();
            qQPlus = null;
        }
    }

    @Override
    public Citation.Category getCategory() {
        return Citation.Category.ADVANCED_ESTIMATION_METHODS;
    }

    private final CorrectionTermCache correctionTermCache;

    protected static final boolean COUNT_TOTAL_OPERATIONS = false;
    protected long gradientCount = 0;
    protected long totalGradientTime = 0;
}
