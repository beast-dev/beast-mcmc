/*
 * LogisticGrowth.java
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

package dr.evolution.coalescent;

/**
 * This class models logistic growth:
 *
 *     N(t) = N0 (1 + c) / (1 + c exp(rt))
 *
 * where t is the time before the present, r the growth rate and c the shape.
 *
 * The shape is held as its log. With the time50 parameterization it is about exp(-r * time50), which
 * is smaller than any double once r * time50 passes 745, and the function was then a constant. The
 * size and its integral are worked out from the log, so that they overflow only where the true value
 * does.
 *
 * There are two ways of giving the shape as a time. setTime50 takes the time at which the population
 * was half of N0, which has to be longer than the doubling time for the function to be a logistic.
 * setInflectionTime takes the time at which it was half of its carrying capacity, N0 (1 + c), and
 * every value of that, of either sign, is a logistic.
 *
 * @author Alexei Drummond
 * @author Andrew Rambaut
 */
public class LogisticGrowth extends ExponentialGrowth {

    private static final double LOG_2 = Math.log(2.0);

    /**
     * Construct demographic model with default settings
     */
    public LogisticGrowth(Type units) {

        super(units);
    }

    /**
     * Sets the shape, c. A negative shape is not a logistic, but it is what setTime50 gives for a
     * time shorter than the doubling time, so its sign is kept.
     */
    public void setShape(double value) {
        setLogShape(Math.log(Math.abs(value)), value < 0.0);
    }

    public double getShape() {
        return negativeShape ? -Math.exp(logShape) : Math.exp(logShape);
    }

    /**
     * Sets the log of the shape, log(c). This is the form in which the shape is held, so a shape too
     * small to be a double can be set.
     */
    public void setLogShape(double value) {
        setLogShape(value, false);
    }

    /**
     * @return the log of the shape, or NaN if the shape is negative.
     */
    public double getLogShape() {
        return negativeShape ? Double.NaN : logShape;
    }

    /**
     * An alternative parameterization of this model. This
     * function sets the time at which there is a 0.5 proportion
     * of N0.
     *
     * The general form for any k where tk is the time at which Nt = N0/k:
     *		c = (k - 1.0) / (exp(r * tk) - k);
     */
    public void setTime50(double time50) {
        // c = 1 / (exp(x) - 2)
        final double x = getGrowthRate() * time50;
        if (x < LOG_2) {
            setLogShape(-Math.log(2.0 - Math.exp(x)), true);
        } else {
            setLogShape(-(x + Math.log1p(-2.0 * Math.exp(-x))), false);
        }
    }

    /**
     * Another parameterization of this model: sets the time at which the population was half of its
     * carrying capacity, N0 (1 + c), which is where it grew fastest. The time can have either sign. A
     * negative one is an inflection that is still to come, so that the population is in its
     * exponential phase at time zero, and the further in the past it is, the nearer the population
     * is to constant.
     *
     * The shape is c = exp(-r * time), so, like setTime50, this uses the growth rate that is set.
     */
    public void setInflectionTime(double time) {
        setLogShape(-getGrowthRate() * time, false);
    }

    /**
     * @return the time at which the population was half of its carrying capacity, or NaN if the
     * shape is negative.
     */
    public double getInflectionTime() {
        return negativeShape ? Double.NaN : -logShape / getGrowthRate();
    }

    /**
     * Sets the shape so that the population was the proportion alpha of N0 at the given time:
     * the general form of setTime50, which is this with alpha = 0.5.
     */
    public void setShapeFromTimeAtAlpha(double time, double alpha) {
        // c = (1 - alpha) / (alpha exp(rt) - 1) = (1 - alpha) / (exp(y) - 1)
        final double y = getGrowthRate() * time + Math.log(alpha);
        setLogShape(Math.log1p(-alpha) - logAbsOneMinusExp(y), y < 0.0);
    }

    // Implementation of abstract methods

    /**
     * Gets the value of the demographic function N(t) at time t.
     *
     * @param t the time
     * @return the value of the demographic function N(t) at time t.
     */
    public double getDemographic(double t) {
        return Math.exp(logSize(t));
    }

    public double getLogDemographic(double t) {
        return logSize(t);
    }

    /**
     * Returns value of demographic intensity function at time t
     * (= integral 1/N(x) dx from 0 to t).
     */
    public double getIntensity(double t) {
        return integral(0.0, t);
    }

    @Override
    public double getIntensityGradient(double finishTime) {
        // 1 / N(t)
        return Math.exp(-logSize(finishTime));
    }

    @Override
    public double getLogDemographicGradient(double finishTime) {
        // -r c exp(rt) / (1 + c exp(rt))
        final double r = getGrowthRate();
        final double e = Math.exp(-(logShape + r * finishTime));
        return -r / (1.0 + (negativeShape ? -e : e));
    }

    /**
     * Returns value of demographic intensity function at time t
     * (= integral 1/N(x) dx from 0 to t).
     */
    public double getInverseIntensity(double x) {

        throw new RuntimeException("Not implemented!");
    }

    public double getIntegral(double start, double finish) {
        return integral(start, finish);
    }

    // The second derivatives inherited from ExponentialGrowth are those of the exponential alone.

    @Override
    public double getIntensitySecondDerivative(double finishTime) {
        throw notImplemented("getIntensitySecondDerivative");
    }

    @Override
    public double getLogDemographicSecondDerivative(double finishTime) {
        throw notImplemented("getLogDemographicSecondDerivative");
    }

    public int getNumArguments() {
        return 3;
    }

    public String getArgumentName(int n) {
        switch (n) {
            case 0:
                return "N0";
            case 1:
                return "r";
            case 2:
                return "c";
        }
        throw new IllegalArgumentException("Argument " + n + " does not exist");
    }

    public double getArgument(int n) {
        switch (n) {
            case 0:
                return getN0();
            case 1:
                return getGrowthRate();
            case 2:
                return getShape();
        }
        throw new IllegalArgumentException("Argument " + n + " does not exist");
    }

    public void setArgument(int n, double value) {
        switch (n) {
            case 0:
                setN0(value);
                break;
            case 1:
                setGrowthRate(value);
                break;
            case 2:
                setShape(value);
                break;
            default:
                throw new IllegalArgumentException("Argument " + n + " does not exist");

        }
    }

    public double getLowerBound(int n) {
        return 0.0;
    }

    public double getUpperBound(int n) {
        return Double.POSITIVE_INFINITY;
    }

    public DemographicFunction getCopy() {
        LogisticGrowth df = new LogisticGrowth(getUnits());
        df.setN0(getN0());
        df.setGrowthRate(getGrowthRate());
        df.setLogShape(logShape, negativeShape);

        return df;
    }

    //
    // private stuff
    //

    /**
     * Every way of setting the shape comes through here.
     */
    private void setLogShape(double logAbsShape, boolean negative) {
        logShape = logAbsShape;
        negativeShape = negative;

        // the two parts of the integral for a positive shape
        proportion = negative ? Double.NaN : Math.exp(-logOnePlusExp(logAbsShape));
        logRemainder = negative ? Double.NaN : -logOnePlusExp(-logAbsShape);
    }

    /**
     * log N(t) = log N0 + log|1 + c| - log|1 + c exp(rt)|
     *
     * @return the log of the size, or NaN where a negative shape makes the size negative
     */
    private double logSize(double t) {
        final double logShapeAtT = logShape + getGrowthRate() * t;
        if (negativeShape && (logShape > 0.0) != (logShapeAtT > 0.0)) {
            // 1 + c and 1 + c exp(rt) have different signs
            return Double.NaN;
        }
        return getLogN0() + logAbsOnePlusShape(logShape) - logAbsOnePlusShape(logShapeAtT);
    }

    /**
     * The integral of 1/N(x) between start and finish:
     *
     *     (finish - start + c (exp(r finish) - exp(r start)) / r) / (N0 (1 + c))
     *
     * For a positive shape this is, with p = 1 / (1 + c),
     *
     *     (p (finish - start) + (1 - p) (exp(r finish) - exp(r start)) / r) / N0
     *
     * in which both terms are positive and 1 + c is never formed, so a shape too large to be a double
     * (an inflection time far in the future) gives the integral of the exponential it has become.
     */
    private double integral(double start, double finish) {
        final double duration = finish - start;
        if (duration == 0.0) {
            return 0.0;
        }

        final double r = getGrowthRate();

        if (!negativeShape) {
            // (1 - p) (exp(r finish) - exp(r start)) / r, as one exponential of the later size times a
            // factor of at most the duration, so that it overflows only where the integral does
            final double rate = Math.abs(r);
            final double growth = Math.exp(logRemainder + r * (r > 0.0 ? finish : start))
                    * (rate == 0.0 ? duration : -Math.expm1(-rate * duration) / rate);

            return (proportion * duration + growth) / getN0();
        }

        final double scale = getN0() * (1.0 + getShape());
        if (scale == 0.0) {
            return Double.POSITIVE_INFINITY;
        }

        // |c| (exp(r finish) - exp(r start)) / r, with the shape in the exponent so that a small one is not lost
        final double growth = Math.exp(logShape + r * finish) * (r == 0.0 ? duration : -Math.expm1(-r * duration) / r);

        return (duration - growth) / scale;
    }

    /**
     * @param logShapeAtT log|c| + rt
     * @return log|1 + c exp(rt)|, for the sign of this shape
     */
    private double logAbsOnePlusShape(double logShapeAtT) {
        return negativeShape ? logAbsOneMinusExp(logShapeAtT) : logOnePlusExp(logShapeAtT);
    }

    /**
     * @return log(1 + exp(x))
     */
    private static double logOnePlusExp(double x) {
        if (x > 0.0) {
            return x + Math.log1p(Math.exp(-x));
        }
        return Math.log1p(Math.exp(x));
    }

    /**
     * @return log|1 - exp(x)|
     */
    private static double logAbsOneMinusExp(double x) {
        if (x > 0.0) {
            return x + Math.log1p(-Math.exp(-x));
        }
        return Math.log(-Math.expm1(x));
    }

    /** log|c|: minus infinity is a shape of zero, which is a constant population */
    private double logShape = Double.NEGATIVE_INFINITY;

    /** true if c is negative */
    private boolean negativeShape = false;

    /** 1 / (1 + c): N0 as a proportion of the carrying capacity. NaN if c is negative. */
    private double proportion = 1.0;

    /** log(c / (1 + c)): the log of the rest of that proportion. NaN if c is negative. */
    private double logRemainder = Double.NEGATIVE_INFINITY;
}
