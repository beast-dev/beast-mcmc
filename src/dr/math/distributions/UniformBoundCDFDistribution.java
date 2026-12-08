/*
 * UniformBoundCDFDistribution.java
 *
 * Copyright © 2002-2026 the BEAST Development Team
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


package dr.math.distributions;

import dr.inference.model.GradientProvider;
import dr.math.UnivariateFunction;

/**
 * The factor that remains on an age a after integrating out a latent time t ~ Uniform(lower, upper) that is
 * only constrained by a > t:
 * <pre>
 *     p(a) = P(t < a) = (min(a, upper) - lower) / (upper - lower)  for a > lower, and 0 otherwise.
 * </pre>
 * This is the uniform CDF evaluated at a; it is a likelihood factor on a, not a normalized density. Its log has
 * derivative 1 / (a - lower) on (lower, upper) and 0 above upper, so a gradient-based sampler is pushed away
 * from the lower bound instead of being rejected at it.
 *
 * @author Philippe Lemey
 */
public class UniformBoundCDFDistribution implements Distribution, GradientProvider {

    private final double lower;
    private final double upper;

    public UniformBoundCDFDistribution(double lower, double upper) {
        if (!(upper > lower)) {
            throw new IllegalArgumentException("upper (" + upper + ") must exceed lower (" + lower + ")");
        }
        this.lower = lower;
        this.upper = upper;
    }

    public double getLower() {
        return lower;
    }

    public double getUpper() {
        return upper;
    }

    @Override
    public double pdf(double x) {
        if (x <= lower) return 0.0;
        if (x >= upper) return 1.0;
        return (x - lower) / (upper - lower);
    }

    @Override
    public double logPdf(double x) {
        if (x <= lower) return Double.NEGATIVE_INFINITY;
        if (x >= upper) return 0.0;
        return Math.log((x - lower) / (upper - lower));
    }

    private double gradientLogPdf(double x) {
        if (x <= lower) return Double.POSITIVE_INFINITY;
        if (x >= upper) return 0.0;
        return 1.0 / (x - lower);
    }

    @Override
    public int getDimension() {
        return 1;
    }

    @Override
    public double[] getGradientLogDensity(Object x) {
        double[] values = GradientProvider.toDoubleArray(x);
        double[] gradient = new double[values.length];
        for (int i = 0; i < values.length; i++) {
            gradient[i] = gradientLogPdf(values[i]);
        }
        return gradient;
    }

    @Override
    public double cdf(double x) {
        throw new UnsupportedOperationException("Not a normalized density");
    }

    @Override
    public double quantile(double y) {
        throw new UnsupportedOperationException("Not a normalized density");
    }

    @Override
    public double mean() {
        throw new UnsupportedOperationException("Not a normalized density");
    }

    @Override
    public double variance() {
        throw new UnsupportedOperationException("Not a normalized density");
    }

    @Override
    public UnivariateFunction getProbabilityDensityFunction() {
        return new UnivariateFunction() {
            @Override
            public double evaluate(double x) {
                return pdf(x);
            }

            @Override
            public double getLowerBound() {
                return lower;
            }

            @Override
            public double getUpperBound() {
                return Double.POSITIVE_INFINITY;
            }
        };
    }
}
