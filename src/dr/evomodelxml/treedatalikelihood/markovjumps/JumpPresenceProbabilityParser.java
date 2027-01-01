/*
 * JumpPresenceProbabilityParser.java
 *
 * Copyright (c) 2002-2026 Alexei Drummond, Andrew Rambaut and Marc Suchard
 *
 * This file is part of BEAST.
 * See the NOTICE file distributed with this work for additional
 * information regarding copyright ownership and licensing.
 */

package dr.evomodelxml.treedatalikelihood.markovjumps;

import dr.evolution.alignment.PatternList;
import dr.evomodel.branchmodel.BranchModel;
import dr.evomodel.substmodel.SubstitutionModel;
import dr.evomodel.treedatalikelihood.BeagleDataLikelihoodDelegate;
import dr.evomodel.treedatalikelihood.DataLikelihoodDelegate;
import dr.evomodel.treedatalikelihood.TreeDataLikelihood;
import dr.evomodel.treedatalikelihood.discrete.AbstractLogAdditiveSubstitutionModelGradient;
import dr.evomodel.treedatalikelihood.markovjumps.JumpPresenceProbability;
import dr.xml.AbstractXMLObjectParser;
import dr.xml.AttributeRule;
import dr.xml.ElementRule;
import dr.xml.XMLObject;
import dr.xml.XMLParseException;
import dr.xml.XMLSyntaxRule;

public class JumpPresenceProbabilityParser extends AbstractXMLObjectParser {

    private static final String PARSER_NAME = "jumpPresenceProbability";
    private static final String TAG = "tag";
    private static final String REPORT_UNCONDITIONAL = "reportUnconditional";
    private static final String SHORTLIST = "shortlist";

    @Override
    public Object parseXMLObject(XMLObject xo) throws XMLParseException {

        TreeDataLikelihood treeDataLikelihood = (TreeDataLikelihood) xo.getChild(TreeDataLikelihood.class);

        DataLikelihoodDelegate delegate = treeDataLikelihood.getDataLikelihoodDelegate();
        if (!(delegate instanceof BeagleDataLikelihoodDelegate)) {
            throw new XMLParseException(PARSER_NAME + " requires a treeDataLikelihood backed by BEAGLE");
        }
        BeagleDataLikelihoodDelegate beagleDelegate = (BeagleDataLikelihoodDelegate) delegate;

        BranchModel branchModel = beagleDelegate.getBranchModel();
        if (branchModel.getSubstitutionModels().size() != 1) {
            throw new XMLParseException(PARSER_NAME + " requires a homogeneous branch model; found " +
                    branchModel.getSubstitutionModels().size() + " substitution models");
        }
        SubstitutionModel substitutionModel = branchModel.getSubstitutionModels().get(0);

        PatternList patternList = beagleDelegate.getPatternList();
        if (patternList.getPatternCount() != 1) {
            throw new XMLParseException(PARSER_NAME + " is for a single-pattern discrete trait; found " +
                    patternList.getPatternCount() + " patterns");
        }

        String tag = xo.getAttribute(TAG, treeDataLikelihood.getId());
        boolean reportUnconditional = xo.getAttribute(REPORT_UNCONDITIONAL, false);
        int shortlist = xo.getAttribute(SHORTLIST, 0);

        AbstractLogAdditiveSubstitutionModelGradient gradient =
                (AbstractLogAdditiveSubstitutionModelGradient)
                        xo.getChild(AbstractLogAdditiveSubstitutionModelGradient.class);
        if (shortlist > 0 && gradient == null) {
            throw new XMLParseException(PARSER_NAME + " with " + SHORTLIST
                    + " needs a gradient child to rank the pairs by, for example a ctmcRateGradient over the "
                    + "same substitution model");
        }

        try {
            return new JumpPresenceProbability(tag,
                    treeDataLikelihood.getTree(),
                    patternList,
                    substitutionModel,
                    branchModel.getRootFrequencyModel(),
                    treeDataLikelihood.getBranchRateModel(),
                    beagleDelegate.getSiteRateModel(),
                    0,
                    reportUnconditional,
                    gradient,
                    shortlist);
        } catch (IllegalArgumentException e) {
            throw new XMLParseException(e.getMessage());
        }
    }

    @Override
    public XMLSyntaxRule[] getSyntaxRules() {
        return rules;
    }

    private final XMLSyntaxRule[] rules = {
            AttributeRule.newStringRule(TAG, true, "The column-name prefix used in the log"),
            AttributeRule.newBooleanRule(REPORT_UNCONDITIONAL, true,
                    "Also report the probability with the data removed, i.e. P(N_ij >= 1 | Theta); averaged " +
                            "over a chain run under the prior this is the prior-predictive probability"),
            AttributeRule.newIntegerRule(SHORTLIST, true,
                    "Compute only this many pairs exactly, choosing them by a first-order gradient screen, " +
                            "and report the screen's own value for the rest; omit it to compute every pair " +
                            "exactly.  Set it to about twice the number of pairs that will be reported, " +
                            "or four times to be comfortable: the ranking is near-exact, but membership " +
                            "is recomputed every logged state, so a pair near the boundary is exact at " +
                            "some states and first order at others"),
            new ElementRule(TreeDataLikelihood.class, "The tree likelihood whose substitution process is used"),
            new ElementRule(AbstractLogAdditiveSubstitutionModelGradient.class,
                    "A gradient over the same substitution model, assembled with mode=\"exact\", "
                            + "used only to rank the pairs when " + SHORTLIST + " is set", 0, 1),
    };

    @Override
    public String getParserDescription() {
        return "Logs P(N_ij >= 1 | Y, Theta), the probability that each state-to-state transition was used at " +
                "least once on the tree, as one minus the ratio of the tree likelihood with that single rate " +
                "deleted from the generator to the ordinary tree likelihood.";
    }

    @Override
    public Class getReturnType() {
        return JumpPresenceProbability.class;
    }

    @Override
    public String getParserName() {
        return PARSER_NAME;
    }
}
