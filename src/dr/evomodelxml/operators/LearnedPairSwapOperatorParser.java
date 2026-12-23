/*
 * LearnedPairSwapOperatorParser.java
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
 * BEAST is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with BEAST; if not, write to the
 * Free Software Foundation, Inc., 51 Franklin St, Fifth Floor,
 * Boston, MA  02110-1301  USA
 */

package dr.evomodelxml.operators;

import dr.evomodel.operators.LearnedPairSwapOperator;
import dr.inference.model.Likelihood;
import dr.inference.model.Parameter;
import dr.inference.operators.MCMCOperator;
import dr.util.Transform;
import dr.xml.*;

import java.util.ArrayList;
import java.util.List;

/**
 * <pre>
 * &lt;learnedPairSwapOperator weight="60" transform="squared" scanAt="2000 6000" freezeAt="16000"
 *         pairsFile="run.pairs.txt"&gt;
 *     &lt;treeDataLikelihood idref="treeLikelihood"/&gt;
 *     &lt;parameter idref="rates"/&gt;        (the rates; screened and swapped)
 *     &lt;parameter idref="localScale"/&gt;   (swapped at the same indices)
 * &lt;/learnedPairSwapOperator&gt;
 * </pre>
 * scanAt and freezeAt count this operator's own calls. See {@link LearnedPairSwapOperator}.
 *
 * @author Marc A. Suchard
 */
public class LearnedPairSwapOperatorParser extends AbstractXMLObjectParser {

    private static final String TRANSFORM = "transform";
    private static final String THRESHOLD = "threshold";
    private static final String RELEVANCE = "relevance";
    private static final String PARTNERS = "partners";
    private static final String SCAN_AT = "scanAt";
    private static final String FREEZE_AT = "freezeAt";
    private static final String MIN_SCORE = "minScore";
    private static final String PAIRS_FILE = "pairsFile";

    public String getParserName() {
        return LearnedPairSwapOperator.OPERATOR_NAME;
    }

    public Object parseXMLObject(XMLObject xo) throws XMLParseException {

        Likelihood likelihood = (Likelihood) xo.getChild(Likelihood.class);
        List<Parameter> parameters = new ArrayList<>();
        for (int i = 0; i < xo.getChildCount(); ++i) {
            if (xo.getChild(i) instanceof Parameter) {
                parameters.add((Parameter) xo.getChild(i));
            }
        }
        int dim = parameters.get(0).getDimension();
        for (Parameter p : parameters) {
            if (p.getDimension() != dim) {
                throw new XMLParseException("Parameter " + p.getId() + " has dimension " + p.getDimension() +
                        ", not " + dim);
            }
        }

        Transform transform = parseTransform(xo.getAttribute(TRANSFORM, "none"));
        double threshold = xo.getAttribute(THRESHOLD, 0.002);
        double relevance = xo.getAttribute(RELEVANCE, -Math.log(0.01));
        int partners = xo.getAttribute(PARTNERS, 5);
        int[] scans = xo.getIntegerArrayAttribute(SCAN_AT);
        long freezeAt = xo.getIntegerAttribute(FREEZE_AT);
        double minScore = xo.getAttribute(MIN_SCORE, 0.01);
        String pairsFile = xo.getStringAttribute(PAIRS_FILE);
        double weight = xo.getDoubleAttribute(MCMCOperator.WEIGHT);

        long[] scanAt = new long[scans.length];
        for (int i = 0; i < scans.length; ++i) {
            if (scans[i] < 1 || scans[i] >= freezeAt) {
                throw new XMLParseException(SCAN_AT + " values must be in 1.." + (freezeAt - 1));
            }
            scanAt[i] = scans[i];
        }

        try {
            return new LearnedPairSwapOperator(likelihood, parameters, transform, threshold, relevance, partners,
                    scanAt, freezeAt, minScore, pairsFile, weight);
        } catch (IllegalArgumentException e) {
            throw new XMLParseException(e.getMessage());
        }
    }

    private static Transform parseTransform(String name) throws XMLParseException {
        for (Transform.Type type : Transform.Type.values()) {
            if (name.equalsIgnoreCase(type.getName())) {
                Transform transform = type.getTransform();
                return transform instanceof Transform.NoTransform ? null : transform;
            }
        }
        throw new XMLParseException("Unrecognized transform type, " + name);
    }

    public String getParserDescription() {
        return "Swaps the values at two related rates of an asymmetric CTMC (and at the same indices of the other " +
                "parameters), with a list of pairs learned during the run from a likelihood screen and the swaps' " +
                "acceptance";
    }

    public Class getReturnType() {
        return LearnedPairSwapOperator.class;
    }

    public XMLSyntaxRule[] getSyntaxRules() {
        return rules;
    }

    private final XMLSyntaxRule[] rules = {
            AttributeRule.newDoubleRule(MCMCOperator.WEIGHT),
            AttributeRule.newStringRule(TRANSFORM, true, "rate = transform(parameter value); default none"),
            AttributeRule.newDoubleRule(THRESHOLD, true,
                    "minimum share of the rate total for an on rate, and minimum gap for an open pair; default 0.002"),
            AttributeRule.newDoubleRule(RELEVANCE, true,
                    "minimum drop in log likelihood when an on rate is set to 0, to screen it; default log(100)"),
            AttributeRule.newIntegerRule(PARTNERS, true,
                    "best partners shortlisted per on rate per scan, besides its reverse; default 5"),
            AttributeRule.newIntegerArrayRule(SCAN_AT, false),
            AttributeRule.newIntegerRule(FREEZE_AT, false),
            AttributeRule.newDoubleRule(MIN_SCORE, true, "minimum score of a kept pair; default 0.01"),
            AttributeRule.newStringRule(PAIRS_FILE, false,
                    "learned pairs are written here at the freeze, and read from here if it exists"),
            new ElementRule(Likelihood.class),
            new ElementRule(Parameter.class, 1, Integer.MAX_VALUE),
    };
}
