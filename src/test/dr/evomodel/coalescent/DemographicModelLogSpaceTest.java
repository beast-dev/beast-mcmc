/*
 * DemographicModelLogSpaceTest.java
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

package test.dr.evomodel.coalescent;

import dr.evolution.coalescent.Intervals;
import dr.evolution.util.Units;
import dr.evomodel.coalescent.CoalescentLikelihood;
import dr.evomodel.coalescent.demographicmodel.ConstantPopulationModel;
import dr.evomodel.coalescent.demographicmodel.DemographicModel;
import dr.evomodel.coalescent.demographicmodel.ExponentialGrowthModel;
import dr.evomodel.coalescent.demographicmodel.LogisticGrowthModel;
import dr.inference.model.Parameter;
import junit.framework.TestCase;

/**
 * A demographic model whose population size parameter is in log space (logSpace="true" on
 * populationSize in the XML) is the same model as the one whose parameter is the size itself.
 */
public class DemographicModelLogSpaceTest extends TestCase {

    private static final Units.Type UNITS = Units.Type.YEARS;

    private static final double TOLERANCE = 1.0E-12;

    private Intervals intervals;

    public void setUp() throws Exception {
        super.setUp();

        // the intervals of the tree ((a:0.4,b:0.4):1.1,(c:0.9,d:0.9):0.6)
        intervals = new Intervals(8);
        for (int i = 0; i < 4; i++) {
            intervals.addSampleEvent(0.0);
        }
        intervals.addCoalescentEvent(0.4);
        intervals.addCoalescentEvent(0.9);
        intervals.addCoalescentEvent(1.5);
    }

    public void testConstant() {
        Parameter size = new Parameter.Default("size", 2.0);
        Parameter logSize = new Parameter.Default("logSize", Math.log(2.0));

        DemographicModel natural = new ConstantPopulationModel(size, UNITS);
        DemographicModel log = new ConstantPopulationModel("constantSize", logSize, UNITS, true);

        assertEquals(-4.329441541680, logLikelihood(natural), 1.0E-11);
        checkSameModel(natural, size, log, logSize);
    }

    public void testExponential() {
        for (boolean usingGrowthRate : new boolean[]{true, false}) {
            Parameter size = new Parameter.Default("size", 2.0);
            Parameter logSize = new Parameter.Default("logSize", Math.log(2.0));

            // a growth rate of 0.5, or the doubling time that gives it
            Parameter rate = new Parameter.Default("rate", usingGrowthRate ? 0.5 : Math.log(2.0) / 0.5);

            DemographicModel natural = new ExponentialGrowthModel(size, rate, UNITS, usingGrowthRate);
            DemographicModel log = new ExponentialGrowthModel("exponentialGrowth", logSize, rate, UNITS,
                    usingGrowthRate, true);

            assertEquals(-3.597274203753, logLikelihood(natural), 1.0E-11);
            checkSameModel(natural, size, log, logSize);
        }
    }

    public void testLogistic() {
        for (boolean usingGrowthRate : new boolean[]{true, false}) {
            Parameter size = new Parameter.Default("size", 2.0);
            Parameter logSize = new Parameter.Default("logSize", Math.log(2.0));
            Parameter rate = new Parameter.Default("rate", usingGrowthRate ? 0.5 : Math.log(2.0) / 0.5);
            Parameter time50 = new Parameter.Default("t50", 0.8);

            DemographicModel natural = new LogisticGrowthModel(size, rate, time50, 0.5, UNITS, usingGrowthRate);
            DemographicModel log = new LogisticGrowthModel("logisticGrowth", logSize, rate, time50, 0.5, UNITS,
                    usingGrowthRate, true);

            assertEquals(-3.362462963140, logLikelihood(natural), 1.0E-11);
            checkSameModel(natural, size, log, logSize);
        }
    }

    /**
     * The logistic model whose third parameter is the inflection time (inflectionTime in the XML, the time
     * at which the population was half of its carrying capacity) is the model with a t50 of
     * log(2 + exp(r time)) / r. Its parameter may be negative, and the other options go with it.
     */
    public void testLogisticInflectionTime() {
        final double r = 2.0;

        // from 60-digit arithmetic, for a size of 3 and a growth rate of 2
        final double[][] expected = {
                {-1.0, -2.9915984280685833},
                {0.0, -2.6910673327608180},
                {0.7, -3.1093818469395479},
                {3.0, -4.7441243088101446}
        };

        for (boolean usingGrowthRate : new boolean[]{true, false}) {
            for (boolean logSpace : new boolean[]{true, false}) {
                for (double[] timeAndLogLikelihood : expected) {
                    final double time = timeAndLogLikelihood[0];
                    final String name = "growth rate " + usingGrowthRate + ", log space " + logSpace + ", time " + time;

                    Parameter size = new Parameter.Default("size", logSpace ? Math.log(3.0) : 3.0);
                    Parameter rate = new Parameter.Default("rate", usingGrowthRate ? r : Math.log(2.0) / r);
                    Parameter time50 = new Parameter.Default("t50", time50(r, time));
                    Parameter inflectionTime = new Parameter.Default("inflectionTime", time);

                    DemographicModel byTime50 = new LogisticGrowthModel("logisticGrowth", size, rate, time50, 0.5,
                            UNITS, usingGrowthRate, logSpace);
                    DemographicModel byInflectionTime = new LogisticGrowthModel("logisticGrowth", size, rate,
                            inflectionTime, 0.5, UNITS, usingGrowthRate, logSpace, true);

                    assertEquals(name, 0.0, time50.getBounds().getLowerLimit(0), 0.0);
                    assertEquals(name, Double.NEGATIVE_INFINITY, inflectionTime.getBounds().getLowerLimit(0), 0.0);
                    assertEquals(name, Double.POSITIVE_INFINITY, inflectionTime.getBounds().getUpperLimit(0), 0.0);

                    assertEquals(name, timeAndLogLikelihood[1], logLikelihood(byInflectionTime), 1.0E-11);
                    assertEquals(name, logLikelihood(byTime50), logLikelihood(byInflectionTime), 1.0E-10);

                    // and after the parameter is changed
                    inflectionTime.setParameterValue(0, time + 0.45);
                    time50.setParameterValue(0, time50(r, time + 0.45));
                    assertTrue(name, Math.abs(logLikelihood(byInflectionTime) - timeAndLogLikelihood[1]) > 1.0E-3);
                    assertEquals(name, logLikelihood(byTime50), logLikelihood(byInflectionTime), 1.0E-10);
                }
            }
        }
    }

    /**
     * @return the time at which the logistic with this inflection time was half of its size at time zero
     */
    private static double time50(double growthRate, double inflectionTime) {
        return Math.log(2.0 + Math.exp(growthRate * inflectionTime)) / growthRate;
    }

    /**
     * The two models give the same likelihood, before and after their parameters are changed, and only the
     * log parameter may be negative.
     */
    private void checkSameModel(DemographicModel natural, Parameter size, DemographicModel log, Parameter logSize) {
        assertEquals(0.0, size.getBounds().getLowerLimit(0), 0.0);
        assertEquals(Double.NEGATIVE_INFINITY, logSize.getBounds().getLowerLimit(0), 0.0);

        assertEquals(logLikelihood(natural), logLikelihood(log), TOLERANCE);

        for (double value : new double[]{0.05, 1.0, 750.0}) {
            size.setParameterValue(0, value);
            logSize.setParameterValue(0, Math.log(value));

            assertEquals("size = " + value, logLikelihood(natural), logLikelihood(log),
                    TOLERANCE * Math.abs(logLikelihood(natural)));
        }
    }

    private double logLikelihood(DemographicModel model) {
        return new CoalescentLikelihood(intervals, model).getLogLikelihood();
    }
}
