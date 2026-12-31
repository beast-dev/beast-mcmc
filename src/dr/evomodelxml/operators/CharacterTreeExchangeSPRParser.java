/*
 * CharacterTreeExchangeSPRParser.java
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

package dr.evomodelxml.operators;

import dr.evomodel.operators.CharacterTreeExchangeSPR;
import dr.evomodel.substmodel.CharacterTreeModel;
import dr.evomodel.substmodel.FrequencyModel;
import dr.inference.distribution.ParametricDistributionModel;
import dr.inference.model.Parameter;
import dr.inference.operators.MCMCOperator;
import dr.xml.*;

/**
 * Parses characterTreeExchangeSPR, a subtree prune and regraft that keeps the other exchangeabilities.
 *
 * @author Xiang Ji
 * @author Marc A. Suchard
 */
public class CharacterTreeExchangeSPRParser extends AbstractXMLObjectParser {

    public static final String RATES = "rates";
    public static final String SLAB = "slab";
    public static final String NEAR_ZERO_WEIGHT = "nearZeroWeight";
    public static final String NEAR_ZERO_SCALE = "nearZeroScale";

    @Override
    public Object parseXMLObject(XMLObject xo) throws XMLParseException {
        final CharacterTreeModel tree = (CharacterTreeModel) xo.getChild(CharacterTreeModel.class);
        final Parameter rates = (Parameter) xo.getElementFirstChild(RATES);
        final FrequencyModel frequencies = (FrequencyModel) xo.getChild(FrequencyModel.class);
        final ParametricDistributionModel slab = (ParametricDistributionModel) xo.getElementFirstChild(SLAB);
        try {
            return new CharacterTreeExchangeSPR(tree, rates, frequencies, slab, xo.getAttribute(NEAR_ZERO_WEIGHT, 0.5),
                    xo.getAttribute(NEAR_ZERO_SCALE, 0.1), xo.getDoubleAttribute(MCMCOperator.WEIGHT));
        } catch (IllegalArgumentException e) {
            throw new XMLParseException(getParserName() + ": " + e.getMessage());
        }
    }

    @Override
    public XMLSyntaxRule[] getSyntaxRules() {
        return rules;
    }

    private final XMLSyntaxRule[] rules = {
            AttributeRule.newDoubleRule(MCMCOperator.WEIGHT),
            AttributeRule.newDoubleRule(NEAR_ZERO_WEIGHT, true),
            AttributeRule.newDoubleRule(NEAR_ZERO_SCALE, true),
            new ElementRule(CharacterTreeModel.class),
            new ElementRule(FrequencyModel.class),
            new ElementRule(RATES, new XMLSyntaxRule[]{new ElementRule(Parameter.class)}),
            new ElementRule(SLAB, new XMLSyntaxRule[]{new ElementRule(ParametricDistributionModel.class)})
    };

    @Override
    public String getParserDescription() {
        return "A subtree prune and regraft of a sampled character tree that also changes the rates, so that the "
                + "exchangeabilities of the states that do not move stay the same";
    }

    @Override
    public Class getReturnType() {
        return CharacterTreeExchangeSPR.class;
    }

    @Override
    public String getParserName() {
        return CharacterTreeExchangeSPR.CHARACTER_TREE_EXCHANGE_SPR;
    }
}
