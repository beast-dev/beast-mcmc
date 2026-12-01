/*
 * MultiTypeBirthDeathGradientParser.java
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

package dr.evomodelxml.speciation;

import dr.evomodel.speciation.MultiTypeBirthDeathGradient;
import dr.inference.model.Likelihood;
import dr.xml.*;

import java.util.ArrayList;
import java.util.List;
import java.util.logging.Logger;

/**
 * @author Yucai Shao
 */
public class MultiTypeBirthDeathGradientParser extends AbstractXMLObjectParser {

    public static final String MULTI_TYPE_BIRTH_DEATH_GRADIENT = "multiTypeBirthDeathGradient";
    public static final String WRT_PARAMETER = "wrtParameter";

    public String getParserName() {
        return MULTI_TYPE_BIRTH_DEATH_GRADIENT;
    }

    public Object parseXMLObject(XMLObject xo) throws XMLParseException {
        String name = xo.getStringAttribute(WRT_PARAMETER);
        List<Likelihood> likelihoods = new ArrayList<Likelihood>();
        for (int i = 0; i < xo.getChildCount(); i++) {
            Object child = xo.getChild(i);
            if (child instanceof Likelihood) likelihoods.add((Likelihood) child);
        }
        MultiTypeBirthDeathGradient gradient;
        try {
            gradient = new MultiTypeBirthDeathGradient(MultiTypeBirthDeathGradient.WrtParameter.factory(name),
                    likelihoods);
        } catch (IllegalArgumentException iae) {
            throw new XMLParseException("<" + MULTI_TYPE_BIRTH_DEATH_GRADIENT + " " + WRT_PARAMETER + "=\"" + name
                    + "\">: " + iae.getMessage());
        }
        int trees = gradient.getTreeCount();
        int entries = gradient.getDimension();
        Logger.getLogger("dr.evomodel").info("Using multi-type birth-death gradient with respect to " + name + " ("
                + entries + (entries == 1 ? " entry" : " entries") + ") over " + trees
                + (trees == 1 ? " tree" : " trees"));
        return gradient;
    }

    public String getParserDescription() {
        return "The gradient of the log density of multi-type birth-death trees of one model with respect to one "
                + "parameter. Combine several in a compoundGradient. Use a hamiltonianMonteCarloOperator, not a "
                + "noUTurnOperator, which stops at the first state of density zero.";
    }

    public Class getReturnType() {
        return MultiTypeBirthDeathGradient.class;
    }

    public XMLSyntaxRule[] getSyntaxRules() {
        return rules;
    }

    private final XMLSyntaxRule[] rules = {
            AttributeRule.newStringRule(WRT_PARAMETER, false, "one of birthRate, deathRate, samplingRate, "
                    + "birthRateAmongTypes, migrationRate, R0, D, S, R0AmongTypes, origin or nodeHeight"),
            new ElementRule(Likelihood.class, "speciationLikelihoods of one model, or compounds of them, whose log "
                    + "densities are summed (nodeHeight takes one treeModel)", 1, Integer.MAX_VALUE)
    };
}
