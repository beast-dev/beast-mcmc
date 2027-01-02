/*
 * LogisticGrowthModelParser.java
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

package dr.evomodelxml.coalescent.demographicmodel;

import dr.evolution.util.Units;
import dr.evomodel.coalescent.demographicmodel.LogisticGrowthModel;
import dr.evoxml.util.XMLUnits;
import dr.inference.model.Parameter;
import dr.xml.*;

import java.util.logging.Logger;

import static dr.evomodelxml.coalescent.demographicmodel.ConstantPopulationModelParser.LOG_SPACE;

/**
 * Parses an element from an XMLObject into LogisticGrowthModel.
 */
public class LogisticGrowthModelParser extends AbstractXMLObjectParser {

    public static String POPULATION_SIZE = "populationSize";
    public static String LOGISTIC_GROWTH_MODEL = "logisticGrowth";

    public static String GROWTH_RATE = "growthRate";
    public static String DOUBLING_TIME = "doublingTime";
    public static String TIME_50 = "t50";
    public static String INFLECTION_TIME = "inflectionTime";
    public static String ALPHA = "alpha";

    public String getParserName() {
        return LOGISTIC_GROWTH_MODEL;
    }

    public Object parseXMLObject(XMLObject xo) throws XMLParseException {

        Units.Type units = XMLUnits.Utils.getUnitsAttr(xo);

        XMLObject cxo = xo.getChild(POPULATION_SIZE);
        boolean logSpace = cxo.getAttribute(LOG_SPACE, false);
        Parameter N0Param = (Parameter) cxo.getChild(Parameter.class);

        boolean usingGrowthRate = true;
        Parameter rParam;
        if (xo.getChild(GROWTH_RATE) != null) {
            cxo = xo.getChild(GROWTH_RATE);
            rParam = (Parameter) cxo.getChild(Parameter.class);
        } else {
            cxo = xo.getChild(DOUBLING_TIME);
            rParam = (Parameter) cxo.getChild(Parameter.class);
            usingGrowthRate = false;
        }

        boolean inflectionTime = xo.getChild(TIME_50) == null;
        cxo = xo.getChild(inflectionTime ? INFLECTION_TIME : TIME_50);
        Parameter cParam = (Parameter) cxo.getChild(Parameter.class);

        String options = "";
        if (!usingGrowthRate) {
            options += ", doubling time parameterization";
        }
        if (inflectionTime) {
            options += ", inflection time parameterization";
        }
        if (logSpace) {
            options += ", population size in log space";
        }
        Logger.getLogger("dr.evomodel").info("Logistic growth coalescent model"
                + (options.isEmpty() ? "" : " (" + options.substring(2) + ")") + ".");

        return new LogisticGrowthModel(LOGISTIC_GROWTH_MODEL, N0Param, rParam, cParam, 0.5, units, usingGrowthRate, logSpace, inflectionTime);
    }

    //************************************************************************
    // AbstractXMLObjectParser implementation
    //************************************************************************

    public String getParserDescription() {
        return "Logistic growth demographic model.";
    }

    public Class getReturnType() {
        return LogisticGrowthModel.class;
    }

    public XMLSyntaxRule[] getSyntaxRules() {
        return rules;
    }

    private XMLSyntaxRule[] rules = new XMLSyntaxRule[]{
            XMLUnits.SYNTAX_RULES[0],
            new ElementRule(POPULATION_SIZE,
                    new XMLSyntaxRule[]{
                            AttributeRule.newBooleanRule(LOG_SPACE, true, "Is this parameter in log space?"),
                            new ElementRule(Parameter.class)},
                    "This parameter represents the population size at time 0 (the time of the last tip of the tree)"),
            new XORRule(

                    new ElementRule(GROWTH_RATE,
                            new XMLSyntaxRule[]{new ElementRule(Parameter.class)},
                            "This parameter determines the rate of growth during the exponential phase. See " +
                                    "exponentialGrowth for details."),
                    new ElementRule(DOUBLING_TIME,
                            new XMLSyntaxRule[]{new ElementRule(Parameter.class)},
                            "This parameter determines the doubling time at peak growth rate.")
            ),
            new XORRule(
                    new ElementRule(TIME_50,
                            new XMLSyntaxRule[]{new ElementRule(Parameter.class)},
                            "This parameter represents the time in the past when the population was half of that which it is" +
                                    "at time zero (not half it's carrying capacity). It is therefore a positive number with " +
                                    "the same units as divergence times. A scale operator is recommended with a starting value " +
                                    "near zero. A lower bound of zero should be employed and an upper bound is recommended."),
                    new ElementRule(INFLECTION_TIME,
                            new XMLSyntaxRule[]{new ElementRule(Parameter.class)},
                            "This parameter represents the time in the past when the population was half of its carrying " +
                                    "capacity, which is when it was growing fastest. It has the same units as divergence " +
                                    "times and can have either sign: a negative value is an inflection that is still to " +
                                    "come, so that the population is in its exponential phase at time zero. A random walk " +
                                    "operator and a prior with a scale in those units are recommended.")
            )
    };
}
