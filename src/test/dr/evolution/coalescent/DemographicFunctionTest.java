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

    /**
     * getLogDemographic is the log of the function's own size. LogisticGrowth has a closed form for the
     * log, which its subclasses must not inherit.
     */
    public void testLogDemographic() {
        for (Map.Entry<String, DemographicFunction> entry : functions.entrySet()) {
            final DemographicFunction function = entry.getValue();
            for (double t : TIMES) {
                assertEquals(entry.getKey() + ".getLogDemographic(" + t + ")",
                        Math.log(function.getDemographic(t)), function.getLogDemographic(t), 1.0E-13);
            }
        }
    }

    /**
     * setLogN0 is setN0 of the exponential, for every subclass of ConstantPopulation, including one that
     * keeps its own N0 (LinearGrowth).
     */
    public void testLogN0() {
        ConstantPopulation constant = new ConstantPopulation(UNITS);

        ExponentialGrowth exponential = new ExponentialGrowth(UNITS);
        exponential.setGrowthRate(0.5);

        LogisticGrowth logistic = new LogisticGrowth(UNITS);
        logistic.setGrowthRate(0.5);
        logistic.setShape(1.0);

        LinearGrowth linear = new LinearGrowth(UNITS);

        for (ConstantPopulation function : new ConstantPopulation[]{constant, exponential, logistic, linear}) {
            final String name = function.getClass().getSimpleName();

            function.setLogN0(Math.log(2.0));
            assertEquals(name + ".getN0()", 2.0, function.getN0(), 1.0E-14);
            assertEquals(name + ".getLogN0()", Math.log(2.0), function.getLogN0(), 1.0E-14);

            function.setN0(3.0);
            assertEquals(name + ".getLogN0()", Math.log(3.0), function.getLogN0(), 1.0E-14);

            function.setLogN0(Math.log(2.0));
        }

        // with the log set, each is the function of setUp, which has N0 = 2
        for (ConstantPopulation function : new ConstantPopulation[]{constant, exponential, logistic}) {
            final String name = function.getClass().getSimpleName();
            final DemographicFunction natural = functions.get(name);
            for (double[] interval : INTERVALS) {
                final double expected = natural.getIntegral(interval[0], interval[1]);
                assertEquals(name + ".getIntegral(" + interval[0] + ", " + interval[1] + ")",
                        expected, function.getIntegral(interval[0], interval[1]), 1.0E-14 * expected);
                assertEquals(name + ".getDemographic(" + interval[1] + ")",
                        natural.getDemographic(interval[1]), function.getDemographic(interval[1]), 1.0E-14);
            }
        }
    }

    /**
     * The shape of the logistic is held as its log: setLogShape and setShape are the same function, a
     * negative shape keeps its sign, and a shape of zero (the default) is a constant population.
     */
    public void testLogisticLogShape() {
        LogisticGrowth natural = logistic(2.0, 0.5);
        natural.setShape(0.3);

        LogisticGrowth log = logistic(2.0, 0.5);
        log.setLogShape(Math.log(0.3));

        assertEquals(0.3, log.getShape(), 1.0E-15);
        assertEquals(Math.log(0.3), log.getLogShape(), 0.0);
        assertEquals(0.3, natural.getShape(), 1.0E-15);
        assertEquals(Math.log(0.3), natural.getLogShape(), 1.0E-15);

        for (double[] interval : INTERVALS) {
            assertEquals(natural.getIntegral(interval[0], interval[1]), log.getIntegral(interval[0], interval[1]), 0.0);
            assertEquals(natural.getDemographic(interval[1]), log.getDemographic(interval[1]), 0.0);
        }

        natural.setShape(-1.5);
        assertEquals(-1.5, natural.getShape(), 1.0E-15);
        assertTrue(Double.isNaN(natural.getLogShape()));

        LogisticGrowth copy = (LogisticGrowth) natural.getCopy();
        assertEquals(-1.5, copy.getShape(), 1.0E-15);
        assertEquals(natural.getDemographic(1.0), copy.getDemographic(1.0), 0.0);

        // no shape set: it is zero, as it was when the shape was held as c
        LogisticGrowth constant = logistic(2.0, 0.5);
        assertEquals(0.0, constant.getShape(), 0.0);
        assertEquals(2.0, constant.getDemographic(3.0), 1.0E-14);
        assertEquals(1.0, constant.getIntegral(1.0, 3.0), 1.0E-14);

        constant.setShape(0.0);
        assertEquals(0.0, constant.getShape(), 0.0);
        assertEquals(2.0, constant.getDemographic(3.0), 1.0E-14);
    }

    /**
     * In the ordinary range the logistic is the closed form that it had when the shape was held as c:
     * N(t) = N0 (1 + c) exp(-rt) / (c + exp(-rt)), with c = 1 / (exp(r time50) - 2). This includes a
     * time50 shorter than the doubling time (r time50 below log 2), which gives a negative shape.
     */
    public void testLogisticAgainstNaturalFormula() {
        for (double N0 : new double[]{0.5, 2.0, 1.0E4}) {
            for (double r : new double[]{0.01, 0.5, 5.0}) {
                for (double x : new double[]{0.2, 0.5, 1.0, 3.0, 8.0, 12.0}) {
                    final double time50 = x / r;

                    LogisticGrowth logistic = logistic(N0, r);
                    logistic.setTime50(time50);

                    final double c = 1.0 / (Math.exp(r * time50) - 2.0);
                    final String name = "N0 = " + N0 + ", r = " + r + ", r time50 = " + x;

                    assertEquals(name + ": shape", c, logistic.getShape(), 1.0E-13 * Math.abs(c));

                    // where the size is half N0
                    assertEquals(name + ": size at time50", 0.5 * N0, logistic.getDemographic(time50), 1.0E-12 * N0);

                    final double[] times = {0.0, 0.3 * time50, 0.9 * time50, 1.4 * time50, 2.0 * time50};
                    for (int i = 1; i < times.length; i++) {
                        final double start = times[i - 1];
                        final double finish = times[i];

                        final double size = N0 * (1.0 + c) * Math.exp(-r * finish) / (c + Math.exp(-r * finish));
                        assertEquals(name + ": size at " + finish, size, logistic.getDemographic(finish),
                                1.0E-12 * size);
                        assertEquals(name + ": log size at " + finish, Math.log(size), logistic.getLogDemographic(finish),
                                1.0E-12);

                        final double integral = (c * (Math.exp(r * finish) - Math.exp(r * start)) / r + finish - start)
                                / ((1.0 + c) * N0);
                        assertEquals(name + ": integral over " + start + ", " + finish, integral,
                                logistic.getIntegral(start, finish), 1.0E-12 * integral);
                        assertEquals(name + ": intensity at " + finish,
                                (c * (Math.exp(r * finish) - 1.0) / r + finish) / ((1.0 + c) * N0),
                                logistic.getIntensity(finish), 1.0E-12 * logistic.getIntensity(finish));
                    }
                }
            }
        }
    }

    /**
     * With the time50 parameterization the shape is about exp(-r time50). When r time50 passed 710 the
     * exponential overflowed, the shape was zero and the function was a constant N0: for the tree here, a
     * log likelihood of -34.67 at r = 75, which is that of a constant 1000.
     *
     * The function is compared with the same logistic started at time50, where its size is N0 / 2 and its
     * shape is an ordinary number, and the log likelihood with values worked out in 60-digit arithmetic.
     * Those are for the decimal times below and not for the doubles nearest to them, which moves the 13th
     * digit when r is this large.
     */
    public void testLogisticAtHighGrowthRate() {
        final double N0 = 1000.0;
        final double time50 = 9.5;
        final double[] coalescentTimes = {7.9, 8.6, 9.2, 9.5, 9.8};

        final double[][] expected = {
                {20.0, -27.991249640335796},
                {74.0, -59182.349443118630},
                {75.0, -78818.436796191221},
                {78.0, -186389.27409298188},
                {200.0, -5.7100369490784214E20}
        };

        for (double[] rateAndLogLikelihood : expected) {
            final double r = rateAndLogLikelihood[0];

            LogisticGrowth logistic = logistic(N0, r);
            logistic.setTime50(time50);

            LogisticGrowth rebased = logistic(0.5 * N0, r);
            rebased.setShape(1.0 / (1.0 - 2.0 * Math.exp(-r * time50)));

            double start = 0.0;
            for (double time : coalescentTimes) {
                final double integral = rebased.getIntegral(start - time50, time - time50);
                assertEquals("r = " + r + ": integral over " + start + ", " + time, integral,
                        logistic.getIntegral(start, time), 1.0E-9 * integral);
                assertEquals("r = " + r + ": log size at " + time, rebased.getLogDemographic(time - time50),
                        logistic.getLogDemographic(time), 1.0E-9);
                start = time;
            }

            // the rebased function is in the ordinary range, where its integral can be checked by quadrature
            final double quadrature = quadrature(rebased, -0.3, 0.3);
            assertEquals("r = " + r + ": rebased integral", quadrature, rebased.getIntegral(-0.3, 0.3),
                    QUADRATURE_TOLERANCE * quadrature);

            assertEquals("r = " + r + ": log likelihood", rateAndLogLikelihood[1],
                    coalescentLogLikelihood(logistic, 6, coalescentTimes), 1.0E-11 * Math.abs(rateAndLogLikelihood[1]));
        }
    }

    /**
     * Far enough into the past the integral is larger than any double. It is then infinite, where an
     * underflow branch used to return a small number (377 over [0, 760] here), and an interval of no
     * length is still zero.
     */
    public void testLogisticIntegralOverLongInterval() {
        LogisticGrowth logistic = logistic(2.0, 1.0);
        logistic.setTime50(5.0);

        final double c = 1.0 / (Math.exp(5.0) - 2.0);

        // c exp(700) / (N0 (1 + c)): the length of the interval is lost in it
        assertEquals(Math.log(c) + 700.0 - Math.log(2.0 * (1.0 + c)), Math.log(logistic.getIntegral(0.0, 700.0)), 1.0E-12);

        assertEquals(Double.POSITIVE_INFINITY, logistic.getIntegral(0.0, 760.0), 0.0);
        assertEquals(Double.POSITIVE_INFINITY, logistic.getIntegral(0.0, 2000.0), 0.0);
        assertEquals(Double.POSITIVE_INFINITY, logistic.getIntegral(790.0, 800.0), 0.0);
        assertEquals(0.0, logistic.getIntegral(2000.0, 2000.0), 0.0);

        // and the size there is small, not zero or negative
        assertEquals(Math.log(2.0 * (1.0 + c)) - Math.log(c) - 2000.0, logistic.getLogDemographic(2000.0), 1.0E-9);
    }

    /**
     * setShapeFromTimeAtAlpha gives the shape for which the size at the time is alpha N0, and setTime50 is
     * that with alpha = 0.5.
     */
    public void testLogisticShapeFromTimeAtAlpha() {
        for (double alpha : new double[]{0.1, 0.5, 0.9}) {
            LogisticGrowth logistic = logistic(2.0, 0.5);
            logistic.setShapeFromTimeAtAlpha(4.0, alpha);
            assertEquals("alpha = " + alpha, alpha * 2.0, logistic.getDemographic(4.0), 1.0E-13);
        }

        LogisticGrowth atAlpha = logistic(2.0, 0.5);
        atAlpha.setShapeFromTimeAtAlpha(4.0, 0.5);

        LogisticGrowth atTime50 = logistic(2.0, 0.5);
        atTime50.setTime50(4.0);

        assertEquals(atTime50.getLogShape(), atAlpha.getLogShape(), 1.0E-13);
    }

    /**
     * setInflectionTime gives the logistic that was half of its carrying capacity, N0 (1 + c), at that
     * time, which is a shape of c = exp(-r time). The time can be negative: the inflection is then still
     * to come. It is the same function as the one with a time50 of log(2 + exp(r time)) / r, which is
     * longer than the doubling time whatever the inflection time is.
     */
    public void testLogisticInflectionTime() {
        for (double N0 : new double[]{0.5, 2.0, 1.0E4}) {
            for (double r : new double[]{0.01, 0.5, 5.0}) {
                for (double x : new double[]{-12.0, -3.0, -0.5, 0.0, 0.4, 2.0, 8.0, 12.0}) {
                    final double time = x / r;
                    final String name = "N0 = " + N0 + ", r = " + r + ", r time = " + x;

                    LogisticGrowth logistic = logistic(N0, r);
                    logistic.setInflectionTime(time);

                    assertEquals(name + ": inflection time", time, logistic.getInflectionTime(),
                            1.0E-13 * Math.max(1.0, Math.abs(time)));
                    assertEquals(name + ": log shape", -x, logistic.getLogShape(), 1.0E-13);

                    final double c = Math.exp(-x);
                    final double capacity = N0 * (1.0 + c);

                    assertEquals(name + ": size at time zero", N0, logistic.getDemographic(0.0), 1.0E-12 * N0);
                    assertEquals(name + ": size at the inflection", 0.5 * capacity, logistic.getDemographic(time),
                            1.0E-12 * capacity);

                    // the same shape set as its log, and as the time50 that it is
                    LogisticGrowth byLogShape = logistic(N0, r);
                    byLogShape.setLogShape(-x);

                    LogisticGrowth byTime50 = logistic(N0, r);
                    byTime50.setTime50(Math.log(2.0 + Math.exp(x)) / r);
                    assertTrue(name + ": time50 is longer than the doubling time", byTime50.getShape() > 0.0);

                    final double[] times = {0.0, 0.3 / r, 1.0 / r, 2.5 / r, 6.0 / r};
                    for (int i = 1; i < times.length; i++) {
                        final double start = times[i - 1];
                        final double finish = times[i];

                        final double size = capacity / (1.0 + c * Math.exp(r * finish));
                        assertEquals(name + ": size at " + finish, size, logistic.getDemographic(finish),
                                1.0E-12 * size);
                        assertEquals(name + ": log size at " + finish, Math.log(size),
                                logistic.getLogDemographic(finish), 1.0E-12);

                        final double integral = (c * (Math.exp(r * finish) - Math.exp(r * start)) / r + finish - start)
                                / capacity;
                        assertEquals(name + ": integral over " + start + ", " + finish, integral,
                                logistic.getIntegral(start, finish), 1.0E-12 * integral);
                        assertEquals(name + ": intensity at " + finish,
                                (c * (Math.exp(r * finish) - 1.0) / r + finish) / capacity,
                                logistic.getIntensity(finish), 1.0E-12 * logistic.getIntensity(finish));

                        assertEquals(name + ": by log shape, integral", byLogShape.getIntegral(start, finish),
                                logistic.getIntegral(start, finish), 0.0);
                        assertEquals(name + ": by log shape, log size", byLogShape.getLogDemographic(finish),
                                logistic.getLogDemographic(finish), 0.0);

                        // the shape from a time50 is a difference of two numbers, so it is not as exact
                        assertEquals(name + ": by time50, integral", byTime50.getIntegral(start, finish),
                                logistic.getIntegral(start, finish), 1.0E-9 * integral);
                        assertEquals(name + ": by time50, log size", byTime50.getLogDemographic(finish),
                                logistic.getLogDemographic(finish), 1.0E-9);
                    }
                }
            }
        }

        LogisticGrowth logistic = logistic(2.0, 0.5);
        logistic.setInflectionTime(1.7);
        for (double[] interval : INTERVALS) {
            final double quadrature = quadrature(logistic, interval[0], interval[1]);
            assertEquals("integral over " + interval[0] + ", " + interval[1], quadrature,
                    logistic.getIntegral(interval[0], interval[1]), QUADRATURE_TOLERANCE * quadrature);
        }

        LogisticGrowth copy = (LogisticGrowth) logistic.getCopy();
        assertEquals(logistic.getInflectionTime(), copy.getInflectionTime(), 0.0);
        assertEquals(logistic.getIntegral(0.5, 3.0), copy.getIntegral(0.5, 3.0), 0.0);

        // a negative shape has no inflection
        logistic.setTime50(0.1);
        assertTrue(Double.isNaN(logistic.getInflectionTime()));
    }

    /**
     * An inflection far in the future is exponential growth and one far in the past is a constant
     * population. That holds where exp(-r time) is not a double (r time of 800 and more, either way),
     * and with no growth the population is constant whatever the time.
     */
    public void testLogisticInflectionTimeLimits() {
        final double N0 = 3.0;
        final double r = 2.0;

        ExponentialGrowth exponential = new ExponentialGrowth(UNITS);
        exponential.setN0(N0);
        exponential.setGrowthRate(r);

        ConstantPopulation constant = new ConstantPopulation(UNITS);
        constant.setN0(N0);

        for (double x : new double[]{-40.0, -800.0, -5000.0, 40.0, 800.0, 5000.0}) {
            LogisticGrowth logistic = logistic(N0, r);
            logistic.setInflectionTime(x / r);

            checkSameFunction("r time = " + x, x < 0.0 ? exponential : constant, logistic, x < 0.0 ? -r : 0.0);
        }

        for (double time : new double[]{-7.0, 0.0, 7.0}) {
            LogisticGrowth logistic = logistic(N0, 0.0);
            logistic.setInflectionTime(time);

            checkSameFunction("no growth, time = " + time, constant, logistic, 0.0);
        }
    }

    private static void checkSameFunction(String name, DemographicFunction expected, LogisticGrowth logistic,
                                          double logDemographicGradient) {
        for (double[] interval : INTERVALS) {
            final double start = interval[0];
            final double finish = interval[1];
            final String at = name + ", at " + finish;

            assertEquals(at + ": size", expected.getDemographic(finish), logistic.getDemographic(finish),
                    1.0E-12 * expected.getDemographic(finish));
            assertEquals(at + ": log size", expected.getLogDemographic(finish), logistic.getLogDemographic(finish),
                    1.0E-12);
            assertEquals(at + ": integral", expected.getIntegral(start, finish), logistic.getIntegral(start, finish),
                    1.0E-12 * expected.getIntegral(start, finish));
            assertEquals(at + ": intensity", expected.getIntensity(finish), logistic.getIntensity(finish),
                    1.0E-12 * expected.getIntensity(finish));
            assertEquals(at + ": intensity gradient", 1.0 / expected.getDemographic(finish),
                    logistic.getIntensityGradient(finish), 1.0E-12 / expected.getDemographic(finish));
            assertEquals(at + ": log size gradient", logDemographicGradient,
                    logistic.getLogDemographicGradient(finish), 1.0E-12);
        }
    }

    private static LogisticGrowth logistic(double N0, double growthRate) {
        LogisticGrowth logistic = new LogisticGrowth(UNITS);
        logistic.setN0(N0);
        logistic.setGrowthRate(growthRate);
        return logistic;
    }

    /**
     * The log likelihood of a tree whose tips are all at time zero, as CoalescentLikelihood works it out.
     */
    private static double coalescentLogLikelihood(DemographicFunction function, int tipCount, double[] coalescentTimes) {
        double logLikelihood = 0.0;
        double start = 0.0;
        int lineageCount = tipCount;
        for (double time : coalescentTimes) {
            logLikelihood -= 0.5 * lineageCount * (lineageCount - 1) * function.getIntegral(start, time);
            logLikelihood -= function.getLogDemographic(time);
            start = time;
            lineageCount--;
        }
        return logLikelihood;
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
