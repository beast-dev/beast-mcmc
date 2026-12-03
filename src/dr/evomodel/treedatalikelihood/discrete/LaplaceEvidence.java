/*
 * LaplaceEvidence.java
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

import com.github.lbfgs4j.liblbfgs.Function;
import dr.inference.hmc.GradientWrtParameterProvider;
import dr.inference.hmc.HessianWrtParameterProvider;
import dr.util.Transform;

import java.util.ArrayList;
import java.util.List;
import java.util.logging.Logger;

/**
 * The curvature of a maximizer's objective at its optimum, in the coordinates it optimizes (y, after the transform),
 * and the Laplace approximation of the log evidence (plan 8 X3), shared by LaplaceApproximation and
 * ApproximateTreeDataLikelihood.
 * <p>
 * With the transformed density l(y) = log p(x(y)) - logJacobian(x(y)) (BEAST's convention: logJacobian is log|dy/dx|,
 * the density HMC samples), maximized at y, and A = -d2 l/dy2 there,
 * <pre>
 *     log Z = l(y) + (k/2) log 2 pi - (1/2) log det A,
 * </pre>
 * which for a Gaussian of standard deviation s gives (1/2) log 2 pi + log s. It is the mode of the transformed density
 * that the approximation needs, so the evidence requires a maximizer that includes the Jacobian; the curvature
 * (and the covariance, for Wald intervals in y) does not.
 * <p>
 * Coordinates held at a bound and the stick-breaking simplex's dependent coordinate are left out: the evidence and
 * covariance are conditional on the held values. The log determinant comes from a Cholesky factorization, so a matrix
 * that is not positive definite (not a maximum, or flat in some direction) fails instead of giving a number.
 * <p>
 * The Hessian comes from one of two sources ({@link HessianSource}). NUMERIC takes central differences of the
 * objective's gradient, which costs two model gradients per coordinate. ANALYTIC takes the full Hessian H of log p in
 * the parameter x from the maximizer's gradient (a {@link HessianWrtParameterProvider}, such as the BEAGLE branch-rate
 * or node-height gradient) and moves it to y = f(x) with the chain rule,
 * <pre>
 *     d2 l/dy2 = J^T H J + d/dy [ g_y(c, y) ],   J = dx/dy,   c = d log p/dx at the mode held fixed,
 * </pre>
 * where g_y(c, y) is the maximizer's own map from an x-gradient to its y-gradient (with the log-Jacobian term when it
 * includes the Jacobian). g_y is affine in c, so J^T v = g_y(v, y) - g_y(0, y), and the second term, which holds the
 * transform's second derivatives and the log-Jacobian's Hessian, is a central difference of g_y over y alone: it
 * evaluates the transform only, never the model. AUTO uses ANALYTIC when the gradient provides a full Hessian and
 * NUMERIC otherwise, or when the full Hessian throws.
 *
 * @author Xiang Ji
 * @author Marc A. Suchard
 */
public class LaplaceEvidence {

    private static final double RELATIVE_STEP = 1E-4;

    private static final Logger LOGGER = Logger.getLogger("dr.evomodel");

    /**
     * Where the Hessian comes from: see the class comment.
     */
    public enum HessianSource {
        AUTO, ANALYTIC, NUMERIC;

        public static HessianSource parse(String name) {
            for (HessianSource source : values()) {
                if (source.name().equalsIgnoreCase(name)) {
                    return source;
                }
            }
            throw new IllegalArgumentException("Unknown Hessian source '" + name + "': use auto, analytic or numeric");
        }
    }

    private final MaximizerWrtParameter maximizer;
    private final int[] coordinates; // the free coordinates of the optimum
    private final double[] mode; // the optimum, in y
    private final double[][] precision; // A, over the free coordinates
    private final double logDet; // log det A
    private final double[][] covariance; // A^-1
    private final HessianSource used; // ANALYTIC or NUMERIC

    /**
     * Computes the curvature at the maximizer's latest optimum with central differences of its gradient.
     *
     * @throws IllegalStateException when the maximizer has not run, or A is not positive definite
     */
    public LaplaceEvidence(MaximizerWrtParameter maximizer) {
        this(maximizer, HessianSource.NUMERIC);
    }

    /**
     * Computes the curvature at the maximizer's latest optimum.
     *
     * @param source where the Hessian comes from: see the class comment
     * @throws IllegalStateException when the maximizer has not run, A is not positive definite, or source is ANALYTIC
     *                               and the gradient provides no full Hessian
     */
    public LaplaceEvidence(MaximizerWrtParameter maximizer, HessianSource source) {
        if (!maximizer.wasExecuted()) {
            throw new IllegalStateException("The maximizer has not run: there is no optimum to approximate at");
        }
        this.maximizer = maximizer;
        this.mode = maximizer.getMinimumPoint(false).clone();

        List<Integer> free = new ArrayList<Integer>();
        List<MaximizerWrtParameter.Coordinate> optimum = maximizer.getOptimum();
        for (int i = 0; i < optimum.size(); ++i) {
            if (optimum.get(i).free && !optimum.get(i).held) {
                free.add(i);
            }
        }
        coordinates = new int[free.size()];
        for (int i = 0; i < coordinates.length; ++i) {
            coordinates[i] = free.get(i);
        }

        double[][] analytic = null;
        if (source != HessianSource.NUMERIC) {
            try {
                analytic = analyticNegativeHessian(maximizer, mode, coordinates);
            } catch (RuntimeException e) {
                if (source == HessianSource.ANALYTIC) {
                    throw new IllegalStateException("No analytic Hessian for " + maximizer.getGradient().getClass()
                            .getSimpleName() + ": " + e.getMessage(), e);
                }
                LOGGER.info("LaplaceEvidence: no analytic Hessian (" + e.getMessage() + "); using central differences");
                maximizer.getFunction().valueAt(mode);
            }
        }
        used = analytic != null ? HessianSource.ANALYTIC : HessianSource.NUMERIC;
        precision = analytic != null ? analytic : negativeHessian(maximizer.getFunction(), mode, coordinates);
        double[][] lower = cholesky(precision);
        double sum = 0.0;
        for (int i = 0; i < lower.length; ++i) {
            sum += Math.log(lower[i][i]);
        }
        logDet = 2.0 * sum;
        covariance = inverse(lower);
    }

    /**
     * @return log Z, the Laplace approximation of the log evidence: defined only when the maximizer maximized the
     * transformed density (includeJacobian), whose mode the approximation is taken at
     * @throws IllegalStateException otherwise
     */
    public double getLogEvidence() {
        if (!maximizer.includesJacobian() && maximizer.getTransform() != null) {
            throw new IllegalStateException("The Laplace evidence needs the mode of the transformed density: maximize " +
                    "with includeJacobian=\"true\"");
        }
        // the objective F is -l(y)
        return -maximizer.getMinimumValue() + coordinates.length / 2.0 * Math.log(2.0 * Math.PI) - 0.5 * logDet;
    }

    /**
     * @return the indices, in the maximized parameter, of the coordinates the curvature covers
     */
    public int[] getCoordinates() {
        return coordinates.clone();
    }

    /**
     * @return the optimum in y, over all coordinates
     */
    public double[] getMode() {
        return mode.clone();
    }

    /**
     * @return A, the negative Hessian of the objective's log density in y, over getCoordinates()
     */
    public double[][] getPrecision() {
        return copy(precision);
    }

    public double[][] getCovariance() {
        return copy(covariance);
    }

    public double getLogDeterminant() {
        return logDet;
    }

    /**
     * @return the source the Hessian came from: ANALYTIC or NUMERIC
     */
    public HessianSource getHessianSource() {
        return used;
    }

    // ---------------------------------------------------------------------------------------------------------------

    // -d2 l/dy2 over the coordinates, by central differences of the objective's gradient (that of -l), symmetrized;
    // the model is left at the mode
    static double[][] negativeHessian(Function function, double[] mode, int[] coordinates) {
        final int k = coordinates.length;
        final double[][] hessian = new double[k][k];
        final double[] point = mode.clone();
        for (int b = 0; b < k; ++b) {
            final int j = coordinates[b];
            final double h = RELATIVE_STEP * Math.max(1.0, Math.abs(mode[j]));
            point[j] = mode[j] + h;
            final double[] plus = function.gradientAt(point);
            point[j] = mode[j] - h;
            final double[] minus = function.gradientAt(point);
            point[j] = mode[j];
            for (int a = 0; a < k; ++a) {
                final int i = coordinates[a];
                // the gradient of the objective is -dl/dy, so this is -d2 l/dy_i dy_j
                hessian[a][b] = (plus[i] - minus[i]) / (2.0 * h);
            }
        }
        function.valueAt(mode);
        for (int a = 0; a < k; ++a) {
            for (int b = 0; b < a; ++b) {
                final double mean = 0.5 * (hessian[a][b] + hessian[b][a]);
                hessian[a][b] = mean;
                hessian[b][a] = mean;
            }
        }
        return hessian;
    }

    // -d2 l/dy2 over the coordinates from the gradient's full Hessian in x and the chain rule (class comment); the
    // model is left at the mode. Throws when the gradient provides no full Hessian.
    static double[][] analyticNegativeHessian(MaximizerWrtParameter maximizer, double[] mode, int[] coordinates) {
        final GradientWrtParameterProvider gradient = maximizer.getGradient();
        if (!(gradient instanceof HessianWrtParameterProvider)) {
            throw new UnsupportedOperationException(gradient.getClass().getSimpleName() + " is not a Hessian provider");
        }
        final Function function = maximizer.getFunction();
        final Transform transform = maximizer.getTransform();
        final boolean jacobian = maximizer.includesJacobian();
        final int n = mode.length;
        if (gradient.getDimension() != n) {
            throw new UnsupportedOperationException("the transform changes the dimension (" + gradient.getDimension()
                    + " to " + n + ")");
        }

        function.gradientAt(mode); // the model at the mode
        final double[][] hx = ((HessianWrtParameterProvider) gradient).getHessianLogDensity();
        final double[] c = gradient.getGradientLogDensity();
        if (hx.length != n || hx[0].length != n) {
            throw new UnsupportedOperationException("the full Hessian is " + hx.length + " x " + hx[0].length +
                    ", not " + n + " x " + n);
        }

        final double[][] hy = new double[n][n]; // d2 l/dy2
        if (transform == null) {
            for (int i = 0; i < n; ++i) {
                System.arraycopy(hx[i], 0, hy[i], 0, n);
            }
        } else {
            // J^T H J: B = J^T H column by column (H is symmetric), then J^T B^T row by row
            final double[] offset = gradientInY(transform, jacobian, new double[n], mode);
            final double[][] b = new double[n][n];
            for (int j = 0; j < n; ++j) {
                final double[] column = new double[n];
                for (int i = 0; i < n; ++i) {
                    column[i] = hx[i][j];
                }
                final double[] mapped = gradientInY(transform, jacobian, column, mode);
                for (int i = 0; i < n; ++i) {
                    b[i][j] = mapped[i] - offset[i];
                }
            }
            for (int i = 0; i < n; ++i) {
                final double[] mapped = gradientInY(transform, jacobian, b[i], mode);
                for (int j = 0; j < n; ++j) {
                    hy[i][j] = mapped[j] - offset[j];
                }
            }
            // the transform's own curvature: d/dy g_y(c, y), with c fixed, by central differences of the transform
            final double[] point = mode.clone();
            for (final int j : coordinates) {
                final double h = RELATIVE_STEP * Math.max(1.0, Math.abs(mode[j]));
                point[j] = mode[j] + h;
                final double[] plus = gradientInY(transform, jacobian, c, point);
                point[j] = mode[j] - h;
                final double[] minus = gradientInY(transform, jacobian, c, point);
                point[j] = mode[j];
                for (final int i : coordinates) {
                    hy[i][j] += (plus[i] - minus[i]) / (2.0 * h);
                }
            }
        }
        // a transform's inverse can write into the model (the ratio transform sets the node heights): put it back
        function.valueAt(mode);

        final int k = coordinates.length;
        final double[][] result = new double[k][k];
        for (int a = 0; a < k; ++a) {
            for (int b = 0; b <= a; ++b) {
                final double mean = -0.5 * (hy[coordinates[a]][coordinates[b]] + hy[coordinates[b]][coordinates[a]]);
                result[a][b] = mean;
                result[b][a] = mean;
            }
        }
        return result;
    }

    // the maximizer's map from an x-gradient of log p to the y-gradient of l at y (MaximizerWrtParameter.evaluate)
    private static double[] gradientInY(Transform transform, boolean jacobian, double[] gradientInX, double[] y) {
        final int n = y.length;
        if (jacobian) {
            final double[] x = transform.inverse(y, 0, n);
            return transform.updateGradientLogDensity(gradientInX, x, 0, n);
        }
        return transform.updateGradientInverseUnWeightedLogDensity(gradientInX, y, 0, n);
    }

    /**
     * @return the lower Cholesky factor of a symmetric positive definite matrix
     * @throws IllegalStateException when the matrix is not positive definite
     */
    public static double[][] cholesky(double[][] matrix) {
        final int n = matrix.length;
        final double[][] lower = new double[n][n];
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j <= i; ++j) {
                double sum = matrix[i][j];
                for (int m = 0; m < j; ++m) {
                    sum -= lower[i][m] * lower[j][m];
                }
                if (i == j) {
                    if (!(sum > 0.0)) {
                        throw new IllegalStateException("The negative Hessian is not positive definite (pivot " + sum +
                                " at coordinate " + i + "): the point is not a maximum, or the density is flat there");
                    }
                    lower[i][i] = Math.sqrt(sum);
                } else {
                    lower[i][j] = sum / lower[j][j];
                }
            }
        }
        return lower;
    }

    // (L L^T)^-1 from the Cholesky factor L
    static double[][] inverse(double[][] lower) {
        final int n = lower.length;
        final double[][] inverseLower = new double[n][n]; // L^-1, lower triangular
        for (int j = 0; j < n; ++j) {
            inverseLower[j][j] = 1.0 / lower[j][j];
            for (int i = j + 1; i < n; ++i) {
                double sum = 0.0;
                for (int m = j; m < i; ++m) {
                    sum -= lower[i][m] * inverseLower[m][j];
                }
                inverseLower[i][j] = sum / lower[i][i];
            }
        }
        final double[][] inverse = new double[n][n];
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j <= i; ++j) {
                double sum = 0.0;
                for (int m = i; m < n; ++m) {
                    sum += inverseLower[m][i] * inverseLower[m][j];
                }
                inverse[i][j] = sum;
                inverse[j][i] = sum;
            }
        }
        return inverse;
    }

    private static double[][] copy(double[][] matrix) {
        final double[][] copy = new double[matrix.length][];
        for (int i = 0; i < matrix.length; ++i) {
            copy[i] = matrix[i].clone();
        }
        return copy;
    }
}
