/*
 * SpectralExpmAdjoint.java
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

package dr.evomodel.coalescent.structured;

import dr.evomodel.substmodel.EigenDecomposition;

import java.util.Arrays;

/**
 * @author Yucai Shao
 */
public final class SpectralExpmAdjoint {

    static final double EIGEN_TOLERANCE = 1.0e-12;

    private SpectralExpmAdjoint() { }

    public static final class Workspace {
        final int stateCount;
        final double[] iexp;
        final double[] transformed;
        final double[] temp;
        final double[] product;
        final double[][] kernel;
        final ComplexBlockKernelUtils.Workspace complexWorkspace = new ComplexBlockKernelUtils.Workspace();

        public Workspace(int stateCount) {
            this.stateCount = stateCount;
            this.iexp = new double[stateCount * stateCount];
            this.transformed = new double[stateCount * stateCount];
            this.temp = new double[stateCount * stateCount];
            this.product = new double[stateCount * stateCount];
            this.kernel = new double[stateCount][stateCount];
        }
    }

    public static boolean hasComplexEigenvalues(EigenDecomposition decomposition, int stateCount) {
        double[] eigenValues = decomposition.getEigenValues();
        if (eigenValues.length <= stateCount) return false;
        for (int i = 0; i < stateCount; ++i) {
            if (Math.abs(eigenValues[stateCount + i]) > EIGEN_TOLERANCE) return true;
        }
        return false;
    }

    public static void exponential(double time, EigenDecomposition eigen, int stateCount,
                                   double[][] target, double[] iexp) {
        boolean real = eigen.getEigenValues().length == stateCount;
        double[] evec = eigen.getEigenVectors();
        double[] eval = eigen.getEigenValues();
        double[] ievc = eigen.getInverseEigenVectors();

        for (int i = 0; i < stateCount; i++) {
            if (real || eval[stateCount + i] == 0.0) {
                double exp = Math.exp(time * eval[i]);
                for (int j = 0; j < stateCount; j++) {
                    iexp[i * stateCount + j] = ievc[i * stateCount + j] * exp;
                }
            } else {
                int i2 = i + 1;
                double b = eval[stateCount + i];
                double expat = Math.exp(time * eval[i]);
                double expatcosbt = expat * Math.cos(time * b);
                double expatsinbt = expat * Math.sin(time * b);
                for (int j = 0; j < stateCount; j++) {
                    iexp[i * stateCount + j] = expatcosbt * ievc[i * stateCount + j] +
                            expatsinbt * ievc[i2 * stateCount + j];
                    iexp[i2 * stateCount + j] = expatcosbt * ievc[i2 * stateCount + j] -
                            expatsinbt * ievc[i * stateCount + j];
                }
                i++;
            }
        }

        for (int i = 0; i < stateCount; i++) {
            for (int j = 0; j < stateCount; j++) {
                double sum = 0.0;
                for (int k = 0; k < stateCount; k++) {
                    sum += evec[i * stateCount + k] * iexp[k * stateCount + j];
                }
                target[i][j] = sum;
            }
        }
    }

    public static void toEigenBasis(EigenDecomposition decomposition, int stateCount,
                                    double[][] matrixAdjoint, double[] transformed, double[] temp) {
        double[] eigenVectors = decomposition.getEigenVectors();
        double[] inverseEigenVectors = decomposition.getInverseEigenVectors();

        Arrays.fill(transformed, 0.0);
        Arrays.fill(temp, 0.0);

        for (int i = 0; i < stateCount; ++i) {
            double[] matrixAdjointRow = matrixAdjoint[i];
            int tempOffset = i * stateCount;
            for (int j = 0; j < stateCount; ++j) {
                double value = matrixAdjointRow[j];
                if (value == 0.0) {
                    continue;
                }
                for (int b = 0; b < stateCount; ++b) {
                    temp[tempOffset + b] += value * inverseEigenVectors[b * stateCount + j];
                }
            }
        }

        for (int i = 0; i < stateCount; ++i) {
            int tempOffset = i * stateCount;
            int eigRowOffset = i * stateCount;
            for (int a = 0; a < stateCount; ++a) {
                double viaLeft = eigenVectors[eigRowOffset + a];
                if (viaLeft == 0.0) {
                    continue;
                }
                int transformedOffset = a * stateCount;
                for (int b = 0; b < stateCount; ++b) {
                    transformed[transformedOffset + b] += viaLeft * temp[tempOffset + b];
                }
            }
        }
    }

    public static void loewnerKernel(double time, EigenDecomposition decomposition, int stateCount,
                                     double[][] target) {
        double[] eigenValues = decomposition.getEigenValues();
        for (int a = 0; a < stateCount; ++a) {
            double lambdaA = time * eigenValues[a];
            double expA = Math.exp(lambdaA);
            for (int b = 0; b < stateCount; ++b) {
                double lambdaB = time * eigenValues[b];
                double kernel = Math.abs(lambdaA - lambdaB) < EIGEN_TOLERANCE
                        ? expA
                        : (expA - Math.exp(lambdaB)) / (lambdaA - lambdaB);
                target[a][b] = time * kernel;
            }
        }
    }

    public static void applyLoewnerKernel(double[][] kernel, double[] transformed, double[] eigenBasisGradient,
                                          int stateCount) {
        for (int a = 0; a < stateCount; ++a) {
            int offset = a * stateCount;
            double[] row = kernel[a];
            for (int b = 0; b < stateCount; ++b) {
                eigenBasisGradient[offset + b] += transformed[offset + b] * row[b];
            }
        }
    }

    public static void fromEigenBasis(EigenDecomposition decomposition, int stateCount,
                                      double[] eigenBasisGradient, double[][] gradient,
                                      double[] temp, double[] product) {
        double[] eigenVectors = decomposition.getEigenVectors();
        double[] inverseEigenVectors = decomposition.getInverseEigenVectors();

        Arrays.fill(product, 0.0);
        Arrays.fill(temp, 0.0);

        for (int i = 0; i < stateCount; ++i) {
            int tempOffset = i * stateCount;
            for (int a = 0; a < stateCount; ++a) {
                double value = inverseEigenVectors[a * stateCount + i];
                if (value == 0.0) {
                    continue;
                }
                int gradientOffset = a * stateCount;
                for (int b = 0; b < stateCount; ++b) {
                    temp[tempOffset + b] += value * eigenBasisGradient[gradientOffset + b];
                }
            }
        }

        for (int i = 0; i < stateCount; ++i) {
            int tempOffset = i * stateCount;
            int outOffset = i * stateCount;
            for (int b = 0; b < stateCount; ++b) {
                double value = temp[tempOffset + b];
                if (value == 0.0) {
                    continue;
                }
                for (int j = 0; j < stateCount; ++j) {
                    product[outOffset + j] += value * eigenVectors[j * stateCount + b];
                }
            }
        }

        for (int i = 0; i < stateCount; ++i) {
            int offset = i * stateCount;
            for (int j = 0; j < stateCount; ++j) {
                gradient[i][j] += product[offset + j];
            }
        }
    }

    public static void addExponentialAdjoint(double time, EigenDecomposition decomposition, int stateCount,
                                             double[][] matrixAdjoint, double[] eigenBasisGradient,
                                             Workspace workspace) {
        toEigenBasis(decomposition, stateCount, matrixAdjoint, workspace.transformed, workspace.temp);
        if (hasComplexEigenvalues(decomposition, stateCount)) {
            ComplexBlockKernelUtils.applyPlan(ComplexBlockKernelUtils.buildPlan(decomposition, time, stateCount),
                    workspace.transformed, eigenBasisGradient, workspace.complexWorkspace, stateCount);
        } else {
            loewnerKernel(time, decomposition, stateCount, workspace.kernel);
            applyLoewnerKernel(workspace.kernel, workspace.transformed, eigenBasisGradient, stateCount);
        }
    }
}
