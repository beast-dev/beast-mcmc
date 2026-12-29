/*
 * StructuredCoalescentLikelihoodParser.java
 *
 * Copyright (c) 2002-2026 Alexei Drummond, Andrew Rambaut and Marc Suchard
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
 */

package dr.evomodel.coalescent.structured;

import dr.evolution.alignment.PatternList;
import dr.evolution.datatype.DataType;
import dr.evolution.tree.MutableTreeModel;
import dr.evolution.tree.TreeUtils;
import dr.evolution.util.TaxonList;
import dr.evomodel.branchratemodel.BranchRateModel;
import dr.evomodel.substmodel.GeneralSubstitutionModel;
import dr.evomodel.substmodel.SubstitutionModel;
import dr.evomodelxml.treedatalikelihood.markovjumps.MarkovJumpsParserUtils;
import dr.inference.model.Parameter;
import dr.xml.*;

import java.util.ArrayList;
import java.util.List;

/**
 * @author Guy Baele
 */
public class StructuredCoalescentLikelihoodParser extends AbstractXMLObjectParser {

    public static final String STRUCTURED_COALESCENT = "structuredCoalescent";
    public static final String TYPE = "type";
    public static final String INCLUDE = "include";
    public static final String EXCLUDE = "exclude";
    public static final String SUB_INTERVALS = "subIntervals";
    private static final String THREADS = "threads";

    public static final String MAP_RECONSTRUCTION = "useMAP";
    public static final String RECONSTRUCTION_TAG = "states";
    public static final String RECONSTRUCTION_TAG_NAME = "stateTagName";
    public static final String GROWTH_RATES = "growthRates";
    public static final String POPULATION_SIZES = "popSizes";
    public static final String BACKWARD = "backward";
    public static final Boolean USE_OLD_CODE = false;
    private static final boolean USE_DELEGATE = true;
    private static final boolean USE_BEAGLE = true;
    public static final String USE_AMBIGUITIES = "useAmbiguities";
    public static final String GRADIENT_IMPLEMENTATION = "gradientImplementation";
    private static final boolean TRANSPOSE = true;

    public String getParserName() {
        return STRUCTURED_COALESCENT;
    }

    public Object parseXMLObject(XMLObject xo) throws XMLParseException {

        TaxonList includeSubtree = null;

        if (xo.hasChildNamed(INCLUDE)) {
            includeSubtree = (TaxonList) xo.getElementFirstChild(INCLUDE);
        }

        List<TaxonList> excludeSubtrees = new ArrayList<>();

        if (xo.hasChildNamed(EXCLUDE)) {
            XMLObject cxo = xo.getChild(EXCLUDE);
            for (int i = 0; i < cxo.getChildCount(); i++) {
                excludeSubtrees.add((TaxonList) cxo.getChild(i));
            }
        }

        int subIntervals = xo.getAttribute(SUB_INTERVALS, 1);

        if (subIntervals != 1) {
            throw new XMLParseException("The number of sub-intervals currently has to be set to 1.");
        }

        // Ancestral state reconstruction parameters
        boolean useMAP = xo.getAttribute(MAP_RECONSTRUCTION, false);
        String tag = xo.getAttribute(RECONSTRUCTION_TAG_NAME, RECONSTRUCTION_TAG);

        boolean useAmbiguities = xo.getAttribute(USE_AMBIGUITIES, true);
        BranchRateModel branchRateModel = (BranchRateModel) xo.getChild(BranchRateModel.class);

        PatternList patternList = (PatternList) xo.getChild(PatternList.class);
        DataType dataType = patternList.getDataType();
        
        if (patternList.areUnique()) {
            throw new XMLParseException("Ancestral state reconstruction cannot be used with compressed (unique) patterns.");
        }

        MutableTreeModel treeModel = (MutableTreeModel) xo.getChild(MutableTreeModel.class);
        GeneralSubstitutionModel generalSubstitutionModel = (GeneralSubstitutionModel) xo.getChild(GeneralSubstitutionModel.class);

        Parameter popSizes = (Parameter) xo.getElementFirstChild(POPULATION_SIZES);
        Parameter r = xo.hasChildNamed(GROWTH_RATES) ? (Parameter) xo.getElementFirstChild(GROWTH_RATES) : null;

        if (r != null) {
            if (popSizes.getDimension() != r.getDimension()) {
                throw new XMLParseException("Mismatch between population sizes and growth rates.");
            }
        }

        if (popSizes.getDimension() != 1) {
            if (generalSubstitutionModel.getDataType().getStateCount() != popSizes.getDimension()) {
                throw new XMLParseException("Mismatch between rate matrix and deme count.");
            }
        }

        DataType stateDataType = generalSubstitutionModel.getDataType();
        if (popSizes.getDimension() > 1) {
            String[] dimensionNames = new String[popSizes.getDimension()];
            String prefix = popSizes.getParameterName();
            for (int i = 0; i < popSizes.getDimension(); i++) {
                dimensionNames[i] = prefix + "." + stateDataType.getCode(i);
            }
            popSizes.setDimensionNames(dimensionNames);
        }

        int threads = xo.getAttribute(THREADS, 1);
        String gradientImplementationName = xo.hasAttribute(GRADIENT_IMPLEMENTATION) ?
                xo.getStringAttribute(GRADIENT_IMPLEMENTATION) : null;

        String name = xo.getId();

        if (treeModel != null) {
            try {
                if (USE_OLD_CODE) {
                    return new OldStructuredCoalescentLikelihood(treeModel, branchRateModel, popSizes, patternList,
                            generalSubstitutionModel, subIntervals, includeSubtree, excludeSubtrees);
                } else {
                    if (USE_DELEGATE) {
                        final BastaLikelihoodDelegate delegate;
                        boolean useAdjoint = "adjoint".equalsIgnoreCase(gradientImplementationName);

                        if (gradientImplementationName != null &&
                                !useAdjoint &&
                                !"legacy".equalsIgnoreCase(gradientImplementationName)) {
                            throw new XMLParseException("Unknown BASTA gradient implementation: " +
                                    gradientImplementationName + ". Use 'adjoint' or 'legacy'.");
                        }

                        if (useAdjoint) {
                            delegate = new AdjointGenericBastaLikelihoodDelegate(name, treeModel,
                                    generalSubstitutionModel.getDataType().getStateCount(), TRANSPOSE,
                                    USE_BEAGLE);
                        } else if (USE_BEAGLE) {
                            delegate = new BeagleBastaLikelihoodDelegate(name, treeModel,
                                    generalSubstitutionModel.getDataType().getStateCount(), TRANSPOSE);
                        } else {
                            delegate = (threads != 1) ?
                                    new ParallelBastaLikelihoodDelegate(name, treeModel,
                                            generalSubstitutionModel.getDataType().getStateCount(), threads, TRANSPOSE) :
                                    new GenericBastaLikelihoodDelegate(name, treeModel,
                                            generalSubstitutionModel.getDataType().getStateCount(), TRANSPOSE);
                        }

                        BastaLikelihood likelihood = new BastaLikelihood(name, treeModel, patternList, generalSubstitutionModel,
                                popSizes, r, branchRateModel, delegate, subIntervals, useAmbiguities,
                                dataType, tag, useMAP);

                        MarkovJumpsParserUtils.parseXMLObject(xo, treeModel, likelihood,
                                likelihood.getRealizedTraitDelegate(), tag);

                        return likelihood;
                    } else {
                        return new FasterStructuredCoalescentLikelihood(treeModel, branchRateModel, popSizes, patternList,
                                dataType, tag, generalSubstitutionModel, subIntervals, includeSubtree, excludeSubtrees,
                                useMAP);
                    }
                }
            } catch (TreeUtils.MissingTaxonException mte) {
                throw new XMLParseException("treeModel missing a taxon from taxon list in " + getParserName() + " element");
            }
        } else {
            throw new XMLParseException("");
        }

    }

    //************************************************************************
    // AbstractXMLObjectParser implementation
    //************************************************************************

    public String getParserDescription() {
        return "A Bayesian structured coalescent approximation model.";
    }

    public Class getReturnType() {
        return BastaLikelihood.class;
    }

    public XMLSyntaxRule[] getSyntaxRules() {
        return rules;
    }

    private final XMLSyntaxRule[] rules = {
            AttributeRule.newIntegerRule(SUB_INTERVALS, true),
            AttributeRule.newIntegerRule(THREADS, true),
            AttributeRule.newStringRule(GRADIENT_IMPLEMENTATION, true),
            AttributeRule.newBooleanRule(MAP_RECONSTRUCTION, true),
//            AttributeRule.newBooleanRule(MARGINAL_LIKELIHOOD, true),
//            AttributeRule.newBooleanRule(CONDITIONAL_PROBABILITIES_IN_LOG_SPACE, true),
            AttributeRule.newStringRule(RECONSTRUCTION_TAG_NAME, true),
            AttributeRule.newBooleanRule(USE_AMBIGUITIES, true),
            new ElementRule(PatternList.class),
            new ElementRule(MutableTreeModel.class),
            new ElementRule(BranchRateModel.class, true),
            new ElementRule(SubstitutionModel.class, true),
            new ElementRule(Parameter.class, true)
    };

}