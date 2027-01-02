/*
 * LogisticGrowthModel.java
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

package dr.evomodel.coalescent.demographicmodel;

import dr.evolution.coalescent.DemographicFunction;
import dr.evolution.coalescent.LogisticGrowth;
import dr.evomodelxml.coalescent.demographicmodel.LogisticGrowthModelParser;
import dr.inference.model.Parameter;
import dr.util.Author;
import dr.util.Citable;
import dr.util.Citation;

import java.util.Collections;
import java.util.List;

/**
 * Logistic growth.
 *
 * @author Alexei Drummond
 * @author Andrew Rambaut
 */
public class LogisticGrowthModel extends DemographicModel implements Citable {

    //
    // Public stuff
    //

    /**
     * Construct demographic model with default settings
     */
    public LogisticGrowthModel(Parameter N0Parameter, Parameter growthRateParameter,
                               Parameter shapeParameter, double alpha, Type units,
                               boolean usingGrowthRate) {

        this(LogisticGrowthModelParser.LOGISTIC_GROWTH_MODEL, N0Parameter, growthRateParameter, shapeParameter, alpha, units, usingGrowthRate);
    }

    /**
     * Construct demographic model with default settings
     */
    public LogisticGrowthModel(String name, Parameter N0Parameter, Parameter growthRateParameter, Parameter shapeParameter, double alpha, Type units, boolean usingGrowthRate) {

        this(name, N0Parameter, growthRateParameter, shapeParameter, alpha, units, usingGrowthRate, false);
    }

    /**
     * Construct demographic model with default settings
     *
     * @param logSpace true if N0Parameter is the log of the population size
     */
    public LogisticGrowthModel(String name, Parameter N0Parameter, Parameter growthRateParameter, Parameter shapeParameter, double alpha, Type units, boolean usingGrowthRate, boolean logSpace) {

        this(name, N0Parameter, growthRateParameter, shapeParameter, alpha, units, usingGrowthRate, logSpace, false);
    }

    /**
     * Construct demographic model with default settings
     *
     * @param logSpace       true if N0Parameter is the log of the population size
     * @param inflectionTime true if shapeParameter is the time at which the population was half of its carrying
     *                       capacity, which can have either sign; false if it is the time at which the
     *                       population was half of N0
     */
    public LogisticGrowthModel(String name, Parameter N0Parameter, Parameter growthRateParameter, Parameter shapeParameter, double alpha, Type units, boolean usingGrowthRate, boolean logSpace, boolean inflectionTime) {

        super(name);

        logisticGrowth = new LogisticGrowth(units);

        this.N0Parameter = N0Parameter;
        this.logSpace = logSpace;
        addVariable(N0Parameter);
        N0Parameter.addBounds(new Parameter.DefaultBounds(Double.POSITIVE_INFINITY,
                logSpace ? Double.NEGATIVE_INFINITY : 0.0, 1));

        this.growthRateParameter = growthRateParameter;
        addVariable(growthRateParameter);
        growthRateParameter.addBounds(new Parameter.DefaultBounds(Double.POSITIVE_INFINITY, 0.0, 1));

        this.shapeParameter = shapeParameter;
        this.inflectionTime = inflectionTime;
        addVariable(shapeParameter);
        shapeParameter.addBounds(new Parameter.DefaultBounds(Double.POSITIVE_INFINITY,
                inflectionTime ? Double.NEGATIVE_INFINITY : 0.0, 1));

        this.alpha = alpha;
        this.usingGrowthRate = usingGrowthRate;

        setUnits(units);
    }


    // general functions

    public DemographicFunction getDemographicFunction() {

        if (logSpace) {
            logisticGrowth.setLogN0(N0Parameter.getParameterValue(0));
        } else {
            logisticGrowth.setN0(N0Parameter.getParameterValue(0));
        }

        if (usingGrowthRate) {
            double r = growthRateParameter.getParameterValue(0);
            logisticGrowth.setGrowthRate(r);
        } else {
            double doublingTime = growthRateParameter.getParameterValue(0);
            logisticGrowth.setDoublingTime(doublingTime);
        }

        final double time = shapeParameter.getParameterValue(0) - getTimeOffset();
        if (inflectionTime) {
            logisticGrowth.setInflectionTime(time);
        } else {
            logisticGrowth.setTime50(time);
        }

        return logisticGrowth;
    }

    //
    // protected stuff
    //

    Parameter N0Parameter = null;
    Parameter growthRateParameter = null;
    Parameter shapeParameter = null;
    double alpha = 0.5;
    LogisticGrowth logisticGrowth = null;
    boolean usingGrowthRate = true;
    private final boolean logSpace;
    private final boolean inflectionTime;

    @Override
    public Citation.Category getCategory() {
        return Citation.Category.TREE_PRIORS;
    }

    @Override
    public String getDescription() {
        return "Logistic Growth Coalescent";
    }

    @Override
    public List<Citation> getCitations() {
        return Collections.singletonList(CITATION);
    }

    public static Citation CITATION = new Citation(
            new Author[]{
                    new Author("OG", "Pybus"),
                    new Author("A", "Rambaut")
            },
            "GENIE: estimating demographic history from molecular phylogenies",
            2001,
            "Bioinformatics",
            18, 1404, 1405
    );
}
