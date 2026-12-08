/*
 * UniformBoundCDFPriorParser.java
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


package dr.inferencexml.distribution;

import dr.inference.distribution.DistributionLikelihood;
import dr.inference.model.Likelihood;
import dr.inference.model.Statistic;
import dr.math.distributions.UniformBoundCDFDistribution;
import dr.xml.*;

/**
 * Parses a prior factor equal to the Uniform(lower, upper) CDF at each statistic. It replaces a latent
 * Uniform(lower, upper) time t with the constraint statistic > t, integrated out exactly.
 *
 * @author Philippe Lemey
 */
public class UniformBoundCDFPriorParser extends AbstractXMLObjectParser {

    public static final String PARSER_NAME = "uniformBoundCDFPrior";
    public static final String LOWER = "lower";
    public static final String UPPER = "upper";

    @Override
    public String getParserName() {
        return PARSER_NAME;
    }

    @Override
    public Object parseXMLObject(XMLObject xo) throws XMLParseException {
        double lower = xo.getDoubleAttribute(LOWER);
        double upper = xo.getDoubleAttribute(UPPER);
        if (!(upper > lower)) {
            throw new XMLParseException("upper must exceed lower in " + xo.getId());
        }

        DistributionLikelihood likelihood = new DistributionLikelihood(new UniformBoundCDFDistribution(lower, upper));
        for (int j = 0; j < xo.getChildCount(); j++) {
            if (xo.getChild(j) instanceof Statistic) {
                likelihood.addData((Statistic) xo.getChild(j));
            } else {
                throw new XMLParseException("illegal element in " + xo.getName() + " element");
            }
        }
        return likelihood;
    }

    @Override
    public XMLSyntaxRule[] getSyntaxRules() {
        return rules;
    }

    private final XMLSyntaxRule[] rules = {
            AttributeRule.newDoubleRule(LOWER),
            AttributeRule.newDoubleRule(UPPER),
            new ElementRule(Statistic.class, 1, Integer.MAX_VALUE)
    };

    @Override
    public String getParserDescription() {
        return "Probability that a latent Uniform(lower, upper) time lies below the statistic, i.e. the "
                + "constraint statistic > t with t integrated out.";
    }

    @Override
    public Class getReturnType() {
        return Likelihood.class;
    }
}
