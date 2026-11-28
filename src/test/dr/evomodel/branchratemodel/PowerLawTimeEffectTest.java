/*
 * PowerLawTimeEffectTest.java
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

package test.dr.evomodel.branchratemodel;

import dr.evomodel.branchratemodel.EffectProvider;
import junit.framework.TestCase;

/**
 * Closed forms of the branch-averaged power-law time effect: log of the mean of max(t, T)^b over [t1, t2],
 * and its derivative in b.
 */
public class PowerLawTimeEffectTest extends TestCase {

    // t1, t2, b, T, log mean, d log mean / d b  (reference values from an independent implementation)
    private static final double[][] REFERENCE = {
            {5.0, 40.0, -0.62, 150.0, -3.106593882339678e+00, 5.010635294096256e+00},    // below T
            {100.0, 400.0, -0.62, 150.0, -3.379754897465076e+00, 5.417377013581016e+00}, // crossing T
            {200.0, 3000.0, -0.62, 150.0, -4.369515182621700e+00, 6.880573090332571e+00}, // above T
            {0.0, 40.0, -0.62, 0.0, -1.319521235288935e+00, 1.057300506745515e+00},     // tip at the present
            {0.0, 4000.0, -0.3, 0.0, -2.131539948091876e+00, 6.865478211530597e+00},
            {10.0, 12.0, -0.62, 0.0, -1.485307111792722e+00, 2.394798423608284e+00},
            {3.0, 900.0, -1.0, 0.0, -5.057926315253188e+00, 3.950503525996211e+00},     // b = -1
            {50.0, 50.0000001, -0.62, 0.0, -2.425454263985451e+00, 3.912023006428146e+00}, // very short branch
            {1.0, 100000.0, 0.0, 0.0, 0.0, 1.051304059537618e+01},                        // b = 0
            {20.0, 600.0, 1.0, 150.0, 5.782498042121675e+00, 5.887968547756708e+00},      // b = 1
    };

    public void testReferenceValues() {
        for (double[] c : REFERENCE) {
            assertEquals(c[4], EffectProvider.PowerLaw.logMean(c[0], c[1], c[2], c[3]), 1E-12);
            assertEquals(c[5], EffectProvider.PowerLaw.logMeanDerivative(c[0], c[1], c[2], c[3]), 1E-12 * Math.max(1.0, Math.abs(c[5])));
        }
    }

    /** At b = 1 the mean is the threshold-adjusted midpoint used by ConstrainedMidPoint (MidPoint when T = 0). */
    public void testCoefficientOneGivesThresholdAdjustedMidpoint() {
        double[][] cases = {{5, 40, 150}, {100, 400, 150}, {200, 3000, 150}, {20, 70, 0}, {0, 20, 0}};
        for (double[] c : cases) {
            final double t1 = c[0], t2 = c[1], T = c[2];
            final double tau = (t2 < T) ? T : (t1 < T) ? (0.5 * t2 * t2 + 0.5 * T * T - T * t1) / (t2 - t1) : 0.5 * (t1 + t2);
            assertEquals(Math.log(tau), EffectProvider.PowerLaw.logMean(t1, t2, 1.0, T), 1E-13);
        }
    }

    /** Against Simpson quadrature of max(t, T)^b on branches that do not end at 0. */
    public void testAgainstQuadrature() {
        double[][] cases = {{5, 40, 150}, {100, 400, 150}, {200, 3000, 150}, {12, 60, 0}, {250, 1200, 0}, {35, 150, 100}};
        double[] exponents = {-1.5, -1.0, -0.62, -0.3, 0.0, 0.4, 1.0};
        for (double[] c : cases) {
            for (double b : exponents) {
                final double t1 = c[0], t2 = c[1], T = c[2];
                final double mean = simpson(t1, t2, b, T, 0) / (t2 - t1);
                assertEquals(Math.log(mean), EffectProvider.PowerLaw.logMean(t1, t2, b, T), 1E-10);
                final double g = simpson(t1, t2, b, T, 1) / simpson(t1, t2, b, T, 0);
                assertEquals(g, EffectProvider.PowerLaw.logMeanDerivative(t1, t2, b, T), 1E-9);
            }
        }
    }

    /** The derivative matches a central difference of the log mean, including at b = -1 and b = 0. */
    public void testDerivativeAgainstFiniteDifference() {
        double[][] cases = {{0, 40, 0}, {0, 4000, 0}, {5, 40, 150}, {100, 400, 150}, {3, 900, 0}, {10, 12, 0}};
        double[] exponents = {-0.9, -0.62, -0.3, 0.0, 0.5};
        final double h = 1E-5;
        for (double[] c : cases) {
            for (double b : exponents) {
                final double fd = (EffectProvider.PowerLaw.logMean(c[0], c[1], b + h, c[2])
                        - EffectProvider.PowerLaw.logMean(c[0], c[1], b - h, c[2])) / (2 * h);
                assertEquals(fd, EffectProvider.PowerLaw.logMeanDerivative(c[0], c[1], b, c[2]), 1E-7);
            }
        }
        for (double b : new double[]{-1.0 + 1E-9, -1.0, -1.0 - 1E-9}) {   // no special case needed at b = -1
            final double fd = (EffectProvider.PowerLaw.logMean(3, 900, b + h, 0) - EffectProvider.PowerLaw.logMean(3, 900, b - h, 0)) / (2 * h);
            assertEquals(fd, EffectProvider.PowerLaw.logMeanDerivative(3, 900, b, 0), 1E-7);
        }
    }

    /** Without a threshold, the mean over a branch ending at height 0 is infinite for b <= -1. */
    public void testDivergence() {
        assertEquals(Double.POSITIVE_INFINITY, EffectProvider.PowerLaw.logMean(0.0, 40.0, -1.0, 0.0));
        assertEquals(Double.POSITIVE_INFINITY, EffectProvider.PowerLaw.logMean(-0.0, 40.0, -1.3, 0.0));
        assertEquals(Double.NEGATIVE_INFINITY, EffectProvider.PowerLaw.logMeanDerivative(0.0, 40.0, -1.0, 0.0));
        assertTrue(Double.isFinite(EffectProvider.PowerLaw.logMean(0.0, 40.0, -1.3, 10.0)));  // finite with a threshold
    }

    public void testZeroLengthBranch() {
        assertEquals(-0.62 * Math.log(50.0), EffectProvider.PowerLaw.logMean(50.0, 50.0, -0.62, 0.0), 1E-15);
        assertEquals(Math.log(50.0), EffectProvider.PowerLaw.logMeanDerivative(50.0, 50.0, -0.62, 0.0), 1E-15);
    }

    /** Composite Simpson rule on [t1, t2] of max(t, T)^b * log(max(t, T))^power, split at T. */
    private static double simpson(double t1, double t2, double b, double T, int power) {
        if (t1 < T && T < t2) {
            return simpson(t1, T, b, T, power) + simpson(T, t2, b, T, power);
        }
        final int n = 20000;
        final double h = (t2 - t1) / n;
        double sum = f(t1, b, T, power) + f(t2, b, T, power);
        for (int i = 1; i < n; ++i) {
            sum += ((i % 2 == 1) ? 4.0 : 2.0) * f(t1 + i * h, b, T, power);
        }
        return sum * h / 3.0;
    }

    private static double f(double t, double b, double T, int power) {
        final double m = Math.max(t, T);
        return Math.pow(m, b) * Math.pow(Math.log(m), power);
    }
}
