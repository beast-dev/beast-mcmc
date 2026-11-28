/*
 * BranchSpecificFixedEffectsParser.java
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

package dr.evomodelxml.branchratemodel;

import dr.evolution.tree.BranchRates;
import dr.evolution.tree.NodeRef;
import dr.evolution.tree.Tree;
import dr.evolution.util.Taxa;
import dr.evolution.util.Taxon;
import dr.evomodel.branchratemodel.BranchSpecificFixedEffects;
import dr.evomodel.branchratemodel.ContinuousBranchValueProvider;
import dr.evomodel.branchratemodel.CountableBranchCategoryProvider;
import dr.evomodel.branchratemodel.PiecewiseLinearTimeDependentModel;
import dr.evomodel.branchratemodel.EffectProvider;
import dr.evomodel.tree.TreeModel;
import dr.inference.model.Parameter;
import dr.math.matrixAlgebra.WrappedVector;
import dr.util.Transform;
import dr.xml.*;

import java.util.ArrayList;
import java.util.List;
import java.util.logging.Logger;

import static dr.evomodelxml.branchratemodel.BranchCategoriesParser.*;

/**
 * @author Marc A. Suchard
 * @author Philippe Lemey
 * @author Xiang Ji
 */
public class BranchSpecificFixedEffectsParser extends AbstractXMLObjectParser {

    public static final String FIXED_EFFECTS = "fixedEffects";
    public static final String FIXED_EFFECTS_MODEL = "fixedEffectsModel";
    public static final String FIXED_EFFECTS_LIKELIHOOD = "fixedEffectsLikelihood";
    public static final String INTERCEPT = "intercept";
    public static final String COEFFICIENT = "coefficient";
    private static final String INCLUDE_INTERCEPT = "includeIntercept";
    private static final String TIME_DEPENDENT_EFFECT = "timeEffect";
    private static final String TIME_MODEL = "model";
    private static final String MID_POINT = "midPoint";
    private static final String POWER_LAW_AVERAGE = "powerLawAverage";
    public static final String CATEGORY = "category";

    public String getParserName() {
        return FIXED_EFFECTS;
    }

    public Object parseXMLObject(XMLObject xo) throws XMLParseException {

//        Parameter allocationParameter = (Parameter) xo.getElementFirstChild(ALLOCATION);
        TreeModel treeModel = (TreeModel) xo.getChild(TreeModel.class);
        Parameter coefficients = (Parameter) xo.getChild(Parameter.class);

        boolean includeIntercept = xo.getAttribute(INCLUDE_INTERCEPT, true);

        // one effect per coefficient: intercept, categories, time effect, log branch rates
        List<EffectProvider> effects = new ArrayList<>();

        if (includeIntercept) {
            effects.add(new EffectProvider.Linear(ContinuousBranchValueProvider.INTERCEPT));
        }

        for (XMLObject xoc : xo.getAllChildren(CATEGORY)) {
            CountableBranchCategoryProvider.CladeBranchCategoryModel cladeModel =
                    new CountableBranchCategoryProvider.CladeBranchCategoryModel(treeModel,
                            new Parameter.Default(treeModel.getNodeCount() -1));

            parseCladeCategories(xoc, cladeModel);

            effects.add(new EffectProvider.Linear(new ContinuousBranchValueProvider.Category(cladeModel), cladeModel));
        }

        if (xo.getAttribute(TIME_DEPENDENT_EFFECT, false)) {
            effects.add(parseTimeEffect(xo));
        }

        for (int i = 0; i < xo.getChildCount(); ++i) {
            Object obj = xo.getChild(i);
            if (obj instanceof BranchRates) {
                effects.add(new EffectProvider.Linear(new ContinuousBranchValueProvider.LogBranchRate((BranchRates) obj), obj));
            }
        }

        Transform transform = (Transform)
                xo.getChild(Transform.class);

        BranchSpecificFixedEffects.Default fixedEffects = new BranchSpecificFixedEffects.Default(
                xo.getId(), effects, coefficients);

        double[][] designMatrix = fixedEffects.getDesignMatrix(treeModel);

        Logger.getLogger("dr.evomodel").info("Using a fixed effects model with initial design matrix:\n"
                + annotateDesignMatrix(designMatrix, treeModel));

        if (transform != null) {
            return new BranchSpecificFixedEffects.Transformed(
                    fixedEffects,
                    transform
            );
        } else {
            return fixedEffects;
        }
    }

    private EffectProvider parseTimeEffect(XMLObject xo) throws XMLParseException {
        final XMLObject cxo = xo.hasChildNamed(TIME_DEPENDENT_EFFECT) ? xo.getChild(TIME_DEPENDENT_EFFECT) : null;
        final String timeModel = (cxo == null) ? MID_POINT : cxo.getStringAttribute(TIME_MODEL, MID_POINT);

        if (POWER_LAW_AVERAGE.equalsIgnoreCase(timeModel)) {
            return new EffectProvider.PowerLaw((Parameter) cxo.getChild(Parameter.class)); // threshold is optional
        } else if (!MID_POINT.equalsIgnoreCase(timeModel)) {
            throw new XMLParseException("Unknown " + TIME_DEPENDENT_EFFECT + " " + TIME_MODEL + ": " + timeModel);
        } else if (cxo != null) {
            Parameter timeThreshold = (Parameter) cxo.getChild(Parameter.class);
            return new EffectProvider.Linear(new ContinuousBranchValueProvider.ConstrainedMidPoint(timeThreshold));
        } else if (xo.getChild(PiecewiseLinearTimeDependentModel.class) != null) {
            PiecewiseLinearTimeDependentModel model = (PiecewiseLinearTimeDependentModel)
                    xo.getChild(PiecewiseLinearTimeDependentModel.class);
            return new EffectProvider.Linear(model);
        } else {
            return new EffectProvider.Linear(new ContinuousBranchValueProvider.MidPoint());
        }
    }

    private String annotateDesignMatrix(double[][] matrix, Tree tree) {
        StringBuilder sb = new StringBuilder();

        int offset = 0;
        for (int i = 0; i < tree.getNodeCount(); ++i) {
            NodeRef node = tree.getNode(i);
            if (node != tree.getRoot()) {
                String row = new WrappedVector.Raw(matrix[offset]).toString();
                Taxon taxon = tree.getNodeTaxon(tree.getNode(i));
                String name = (taxon != null) ? taxon.getId() : "(not external)";
                sb.append("\t").append(row).append(" : ").append(name).append("\n");

                ++offset;
            }
        }

        return sb.toString();
    }

    //************************************************************************
    // AbstractXMLObjectParser implementation
    //************************************************************************

    public String getParserDescription() {
        return "This element provides a clock consisting of a mixture of fixed effects and random effects.";
    }

    public Class getReturnType() {
        return BranchSpecificFixedEffects.class;
    }

    public XMLSyntaxRule[] getSyntaxRules() {
        return rules;
    }

    private final XMLSyntaxRule[] rules = {
            AttributeRule.newBooleanRule(INCLUDE_INTERCEPT, true),
            new ElementRule(TreeModel.class),
            new ElementRule(Parameter.class),
            new ElementRule(BranchRates.class, 0, Integer.MAX_VALUE),
            new ElementRule(LocalClockModelParser.CLADE,
                    new XMLSyntaxRule[]{
                            AttributeRule.newIntegerRule(CATEGORY, false),
                            AttributeRule.newBooleanRule(LocalClockModelParser.INCLUDE_STEM, true, "determines whether or not the stem branch above this clade is included in the siteModel (default false)."),
                            AttributeRule.newBooleanRule(LocalClockModelParser.EXCLUDE_CLADE, true, "determines whether to exclude actual branches of the clade from the siteModel (default false)."),
                            new ElementRule(Taxa.class, "A set of taxa which defines a clade to apply a different site model to"),
                    }, 0, Integer.MAX_VALUE),
    };
}
