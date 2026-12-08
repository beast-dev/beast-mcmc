/*
 * TMRCAPriorGradientParser.java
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

package dr.evomodelxml.tree;

import dr.evomodel.tree.TMRCAPriorGradient;
import dr.evomodel.tree.TreeModel;
import dr.inference.distribution.DistributionLikelihood;
import dr.inference.model.Likelihood;
import dr.xml.*;

/**
 * Parses a tmrcaPriorGradient: the node-height gradient of a prior on tmrcaStatistics, e.g.
 * <pre>
 * &lt;tmrcaPriorGradient id="calibrationGradient"&gt;
 *     &lt;normalPrior idref="age(clade).prior"/&gt;
 *     &lt;treeModel idref="treeModel"/&gt;
 * &lt;/tmrcaPriorGradient&gt;
 * </pre>
 *
 * @author Philippe Lemey
 */
public class TMRCAPriorGradientParser extends AbstractXMLObjectParser {

    public static final String TMRCA_PRIOR_GRADIENT = "tmrcaPriorGradient";

    @Override
    public Object parseXMLObject(XMLObject xo) throws XMLParseException {
        Likelihood prior = (Likelihood) xo.getChild(Likelihood.class);
        TreeModel tree = (TreeModel) xo.getChild(TreeModel.class);

        if (!(prior instanceof DistributionLikelihood)) {
            throw new XMLParseException("The prior in " + getParserName()
                    + " must be a univariate prior on tmrcaStatistics (e.g. normalPrior)");
        }

        try {
            return new TMRCAPriorGradient((DistributionLikelihood) prior, tree);
        } catch (IllegalArgumentException e) {
            throw new XMLParseException(e.getMessage());
        }
    }

    @Override
    public XMLSyntaxRule[] getSyntaxRules() {
        return rules;
    }

    private final XMLSyntaxRule[] rules = {
            new ElementRule(Likelihood.class),
            new ElementRule(TreeModel.class)
    };

    @Override
    public String getParserDescription() {
        return "Gradient of a prior on tmrcaStatistics with respect to the internal node heights";
    }

    @Override
    public Class getReturnType() {
        return TMRCAPriorGradient.class;
    }

    @Override
    public String getParserName() {
        return TMRCA_PRIOR_GRADIENT;
    }
}
