/*
 * UniformBoundCDFDistributionTest.java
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


package test.dr.math.distributions;

import dr.math.distributions.UniformBoundCDFDistribution;
import junit.framework.TestCase;

/**
 * Checks the integrated-out uniform bound against direct integration and its gradient against
 * central differences.
 */
public class UniformBoundCDFDistributionTest extends TestCase {

    private final UniformBoundCDFDistribution distribution = new UniformBoundCDFDistribution(77.0, 104.0);

    public void testMatchesIntegralOverLatentTime() {
        // P(t < a) for t ~ U(77, 104), by midpoint integration of the indicator
        double[] ages = {76.0, 77.5, 90.0, 103.9, 150.0};
        int n = 200000;
        for (double a : ages) {
            double sum = 0.0;
            for (int i = 0; i < n; i++) {
                double t = 77.0 + (i + 0.5) * 27.0 / n;
                if (a > t) sum += 1.0;
            }
            assertEquals(sum / n, distribution.pdf(a), 1E-5);
        }
        assertEquals(Double.NEGATIVE_INFINITY, distribution.logPdf(76.0));
        assertEquals(0.0, distribution.logPdf(150.0), 0.0);
    }

    public void testGradient() {
        double[] ages = {77.01, 80.0, 95.0, 103.0, 120.0};
        for (double a : ages) {
            double h = 1E-6;
            double numeric = (distribution.logPdf(a + h) - distribution.logPdf(a - h)) / (2 * h);
            double analytic = distribution.getGradientLogDensity(new double[]{a})[0];
            assertEquals(numeric, analytic, 1E-5 * Math.max(1.0, Math.abs(analytic)));
        }
    }
}
