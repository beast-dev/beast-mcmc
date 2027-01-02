/*
 * DemographicFunctionTest.java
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

package test.dr.evolution.coalescent;

import dr.evolution.coalescent.CataclysmicDemographic;
import dr.evolution.coalescent.ConstExponential;
import dr.evolution.coalescent.ConstLogistic;
import dr.evolution.coalescent.ConstantPopulation;
import dr.evolution.coalescent.DemographicFunction;
import dr.evolution.coalescent.ExpConstExpDemographic;
import dr.evolution.coalescent.ExpConstant;
import dr.evolution.coalescent.Expansion;
import dr.evolution.coalescent.ExponentialExponential;
import dr.evolution.coalescent.ExponentialGrowth;
import dr.evolution.coalescent.ExponentialLogistic;
import dr.evolution.coalescent.ExponentialSawtooth;
import dr.evolution.coalescent.FlexibleGrowth;
import dr.evolution.coalescent.LinearGrowth;
import dr.evolution.coalescent.LogisticGrowth;
import dr.evolution.coalescent.MultiEpochExponential;
import dr.evolution.coalescent.PowerLawGrowth;
import dr.evolution.util.Units;
import dr.evomodel.epidemiology.LogisticGrowthN0;
import junit.framework.TestCase;

import java.util.LinkedHashMap;
import java.util.Map;

/**
 * Checks that a demographic function answers for itself. Many of the functions are subclasses of another
 * concrete function (ConstantPopulation, ExponentialGrowth, LogisticGrowth), and one that changes
 * getDemographic without overriding getIntegral or a derivative returns the closed form of its superclass
 * (issue #1323). So, for each function: the integral of 1/N is that of its own getDemographic, and each
 * derivative is either its own or refused with an exception.
 */
public class DemographicFunctionTest extends TestCase {

    private static final Units.Type UNITS = Units.Type.YEARS;

    // these straddle every change point of the functions below
    private static final double[][] INTERVALS = {{0.0, 0.5}, {0.5, 1.5}, {1.5, 3.0}, {3.0, 5.0}};

    // away from the change points, and from the jumps of the sawtooth
    private static final double[] TIMES = {0.7, 2.2, 4.0};

    private static final int QUADRATURE_STEPS = 200000;
    private static final double QUADRATURE_TOLERANCE = 1.0E-5;

    private static final double H = 1.0E-4;
    private static final double DERIVATIVE_TOLERANCE = 1.0E-6;

    private interface Derivative {
        double at(double t);
    }

    private Map<String, DemographicFunction> functions;

    public void setUp() throws Exception {
        super.setUp();

        functions = new LinkedHashMap<String, DemographicFunction>();

        ConstantPopulation constant = new ConstantPopulation(UNITS);
        constant.setN0(2.0);
        functions.put("ConstantPopulation", constant);

        ExponentialGrowth exponential = new ExponentialGrowth(UNITS);
        exponential.setN0(2.0);
        exponential.setGrowthRate(0.5);
        functions.put("ExponentialGrowth", exponential);

        // constant at N0 exp(-r) back to time 1, exponential before that
        ExpConstant expConstant = new ExpConstant(UNITS);
        expConstant.setN0(2.0);
        expConstant.setGrowthRate(0.5);
        expConstant.setTransitionTime(1.0);
        functions.put("ExpConstant", expConstant);

        // exponential back to time log(N0/N1)/r = 2.77, constant at N1 before that
        ConstExponential constExponential = new ConstExponential(UNITS);
        constExponential.setN0(2.0);
        constExponential.setGrowthRate(0.5);
        constExponential.setN1(0.5);
        functions.put("ConstExponential", constExponential);

        // jumps back to N0 at times 1.05, 2.55, 4.05
        ExponentialSawtooth sawtooth = new ExponentialSawtooth(UNITS);
        sawtooth.setN0(2.0);
        sawtooth.setGrowthRate(0.5);
        sawtooth.setWavelength(1.5);
        sawtooth.setOffset(0.3);
        functions.put("ExponentialSawtooth", sawtooth);

        CataclysmicDemographic cataclysm = new CataclysmicDemographic(UNITS);
        cataclysm.setN0(2.0);
        cataclysm.setGrowthRate(0.5);
        cataclysm.setDeclineRate(0.8);
        cataclysm.setCataclysmTime(1.0);
        functions.put("CataclysmicDemographic", cataclysm);

        // exponential back to time 1, constant until time 2, exponential before that
        ExpConstExpDemographic expConstExp = new ExpConstExpDemographic(UNITS);
        expConstExp.setN0(2.0);
        expConstExp.setGrowthRate(0.5);
        expConstExp.setGrowthRate2(0.3);
        expConstExp.setTime1(1.0);
        expConstExp.setPlateauTime(1.0);
        functions.put("ExpConstExpDemographic", expConstExp);

        Expansion expansion = new Expansion(UNITS);
        expansion.setN0(2.0);
        expansion.setGrowthRate(0.5);
        expansion.setN1(0.5);
        functions.put("Expansion", expansion);

        ExponentialExponential exponentialExponential = new ExponentialExponential(UNITS);
        exponentialExponential.setN0(2.0);
        exponentialExponential.setGrowthRate(0.5);
        exponentialExponential.setAncestralGrowthRate(0.2);
        exponentialExponential.setTransitionTime(1.0);
        functions.put("ExponentialExponential", exponentialExponential);

        LogisticGrowth logistic = new LogisticGrowth(UNITS);
        logistic.setN0(2.0);
        logistic.setGrowthRate(0.5);
        logistic.setShape(1.0);
        functions.put("LogisticGrowth", logistic);

        ConstLogistic constLogistic = new ConstLogistic(UNITS);
        constLogistic.setN0(2.0);
        constLogistic.setGrowthRate(0.5);
        constLogistic.setShape(1.0);
        constLogistic.setN1(0.5);
        functions.put("ConstLogistic", constLogistic);

        ExponentialLogistic exponentialLogistic = new ExponentialLogistic(UNITS);
        exponentialLogistic.setN0(2.0);
        exponentialLogistic.setGrowthRate(0.5);
        exponentialLogistic.setShape(1.0);
        exponentialLogistic.setTime(2.0);
        exponentialLogistic.setR1(0.1);
        functions.put("ExponentialLogistic", exponentialLogistic);

        LogisticGrowthN0 logisticN0 = new LogisticGrowthN0(UNITS);
        logisticN0.setN0(2.0);
        logisticN0.setGrowthRate(0.5);
        logisticN0.setT50(2.0);
        functions.put("LogisticGrowthN0", logisticN0);
    }

    /**
     * getIntegral is the integral of 1/N for the function's own N.
     */
    public void testIntegralAgainstQuadrature() {
        for (Map.Entry<String, DemographicFunction> entry : functions.entrySet()) {
            final DemographicFunction function = entry.getValue();
            for (double[] interval : INTERVALS) {
                final double expected = quadrature(function, interval[0], interval[1]);
                assertEquals(entry.getKey() + ".getIntegral(" + interval[0] + ", " + interval[1] + ")",
                        expected, function.getIntegral(interval[0], interval[1]),
                        QUADRATURE_TOLERANCE * expected);
            }
        }
    }

    /**
     * getIntegral and getIntensity agree, for the functions that have an intensity.
     */
    public void testIntegralAgainstIntensity() {
        int compared = 0;
        for (Map.Entry<String, DemographicFunction> entry : functions.entrySet()) {
            final DemographicFunction function = entry.getValue();
            for (double[] interval : INTERVALS) {
                final double expected;
                try {
                    expected = function.getIntensity(interval[1]) - function.getIntensity(interval[0]);
                } catch (RuntimeException e) {
                    continue; // no intensity: its integral is numerical
                }
                assertEquals(entry.getKey() + ".getIntegral(" + interval[0] + ", " + interval[1] + ")",
                        expected, function.getIntegral(interval[0], interval[1]),
                        QUADRATURE_TOLERANCE * expected);
                compared++;
            }
        }
        // all but ExponentialExponential and ExponentialLogistic
        assertEquals(11 * INTERVALS.length, compared);
    }

    /**
     * The example of issue #1323: the size is 2 exp(-0.5) on [0, 1], and ExponentialGrowth's closed form
     * gave (exp(0.25) - 1) / (2 * 0.5) = 0.2840 for the integral over [0, 0.5].
     */
    public void testIssue1323Example() {
        ExpConstant expConstant = new ExpConstant(UNITS);
        expConstant.setN0(2.0);
        expConstant.setGrowthRate(0.5);
        expConstant.setTransitionTime(1.0);

        assertEquals(0.5 / (2.0 * Math.exp(-0.5)), expConstant.getIntegral(0.0, 0.5), 1.0E-14);
    }

    /**
     * A derivative is that of the function's own N, or it is refused.
     */
    public void testDerivativesAreOwnOrRefused() {
        for (Map.Entry<String, DemographicFunction> entry : functions.entrySet()) {
            checkDerivatives(entry.getKey(), entry.getValue(), true);
        }
    }

    /**
     * The three functions that have derivatives do answer, so that the test above is not passed by
     * refusing everything.
     */
    public void testOwnDerivativesAreAnswered() {
        for (double t : TIMES) {
            functions.get("ConstantPopulation").getIntensityGradient(t);

            final DemographicFunction exponential = functions.get("ExponentialGrowth");
            exponential.getIntensityGradient(t);
            exponential.getIntensitySecondDerivative(t);
            exponential.getLogDemographicGradient(t);
            exponential.getLogDemographicSecondDerivative(t);

            final DemographicFunction logistic = functions.get("LogisticGrowth");
            logistic.getIntensityGradient(t);
            logistic.getLogDemographicGradient(t);
        }
        checkDerivatives("ExponentialGrowth", functions.get("ExponentialGrowth"), false);
    }

    /**
     * The subclasses of ConstantPopulation that are not exponential: LinearGrowth, PowerLawGrowth and
     * FlexibleGrowth are defined for negative times, and MultiEpochExponential has no intensity.
     */
    public void testIntensityGradientOfOtherConstantPopulationSubclasses() {
        LinearGrowth linear = new LinearGrowth(UNITS);
        linear.setN0(2.0);

        PowerLawGrowth powerLaw = new PowerLawGrowth(UNITS);
        powerLaw.setN0(2.0);
        powerLaw.setR(1.5);

        FlexibleGrowth flexible = new FlexibleGrowth(UNITS);
        flexible.setN0(2.0);
        flexible.setR(1.5);
        flexible.setK(0.7);

        for (final DemographicFunction function : new DemographicFunction[]{linear, powerLaw, flexible}) {
            for (double t : new double[]{-0.7, -2.2}) {
                check(function.getClass().getSimpleName() + ".getIntensityGradient(" + t + ")",
                        new Derivative() {
                            public double at(double time) {
                                return function.getIntensityGradient(time);
                            }
                        }, t, 1.0 / function.getDemographic(t), true);
            }
        }

        final MultiEpochExponential multiEpoch = new MultiEpochExponential(UNITS, 2);
        multiEpoch.setN0(2.0);
        multiEpoch.setGrowthRate(0, 0.5);
        multiEpoch.setGrowthRate(1, 0.2);
        multiEpoch.setTransitionTime(0, 1.0);

        for (double t : TIMES) {
            check("MultiEpochExponential.getIntensityGradient(" + t + ")",
                    new Derivative() {
                        public double at(double time) {
                            return multiEpoch.getIntensityGradient(time);
                        }
                    }, t, 1.0 / multiEpoch.getDemographic(t), true);
        }
    }

    private void checkDerivatives(String name, final DemographicFunction function, boolean mayRefuse) {
        for (double t : TIMES) {
            final double inverseBefore = 1.0 / function.getDemographic(t - H);
            final double inverseAfter = 1.0 / function.getDemographic(t + H);
            final double logBefore = Math.log(function.getDemographic(t - H));
            final double logHere = Math.log(function.getDemographic(t));
            final double logAfter = Math.log(function.getDemographic(t + H));

            check(name + ".getIntensityGradient(" + t + ")",
                    new Derivative() {
                        public double at(double time) {
                            return function.getIntensityGradient(time);
                        }
                    }, t, 1.0 / function.getDemographic(t), mayRefuse);

            check(name + ".getIntensitySecondDerivative(" + t + ")",
                    new Derivative() {
                        public double at(double time) {
                            return function.getIntensitySecondDerivative(time);
                        }
                    }, t, (inverseAfter - inverseBefore) / (2.0 * H), mayRefuse);

            check(name + ".getLogDemographicGradient(" + t + ")",
                    new Derivative() {
                        public double at(double time) {
                            return function.getLogDemographicGradient(time);
                        }
                    }, t, (logAfter - logBefore) / (2.0 * H), mayRefuse);

            check(name + ".getLogDemographicSecondDerivative(" + t + ")",
                    new Derivative() {
                        public double at(double time) {
                            return function.getLogDemographicSecondDerivative(time);
                        }
                    }, t, (logAfter - 2.0 * logHere + logBefore) / (H * H), mayRefuse);
        }
    }

    private void check(String message, Derivative derivative, double t, double expected, boolean mayRefuse) {
        final double value;
        try {
            value = derivative.at(t);
        } catch (RuntimeException e) {
            if (!mayRefuse) {
                fail(message + " is refused: " + e.getMessage());
            }
            return;
        }
        assertEquals(message, expected, value, DERIVATIVE_TOLERANCE * Math.max(1.0, Math.abs(expected)));
    }

    /**
     * The integral of 1/N by the midpoint rule.
     */
    private static double quadrature(DemographicFunction function, double start, double finish) {
        final double step = (finish - start) / QUADRATURE_STEPS;
        double sum = 0.0;
        for (int i = 0; i < QUADRATURE_STEPS; i++) {
            sum += 1.0 / function.getDemographic(start + (i + 0.5) * step);
        }
        return sum * step;
    }
}
