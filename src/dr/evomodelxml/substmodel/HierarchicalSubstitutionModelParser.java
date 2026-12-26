/*
 * HierarchicalSubstitutionModelParser.java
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

package dr.evomodelxml.substmodel;

import dr.evolution.alignment.HierarchicalRateAggregatedPattern;
import dr.evolution.alignment.PatternList;
import dr.evolution.datatype.DataType;
import dr.evolution.datatype.Nucleotides;
import dr.evolution.io.NewickImporter;
import dr.evolution.tree.NodeRef;
import dr.evolution.tree.Tree;
import dr.evomodel.branchmodel.BranchModel;
import dr.evomodel.substmodel.AbstractHierarchicalRateProvider;
import dr.evomodel.substmodel.CharacterTreeContraction;
import dr.evomodel.substmodel.CharacterTreeModel;
import dr.evomodel.substmodel.ContractedRatesProvider;
import dr.evomodel.substmodel.EqualRatesProvider;
import dr.evomodel.substmodel.FrequencyModel;
import dr.evomodel.substmodel.GeneralSubstitutionModel;
import dr.evomodel.substmodel.HierarchicalSubstitutionModel;
import dr.evomodel.substmodel.RelativeRatesProvider;
import dr.evomodel.substmodel.SubstitutionModel;
import dr.evomodel.substmodel.nucleotide.HKY;
import dr.evomodel.substmodel.nucleotide.TN93;
import dr.evomodel.tree.TreeModel;
import dr.inference.model.Parameter;
import dr.xml.*;

import java.util.ArrayList;
import java.util.BitSet;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.logging.Logger;

/**
 * Hierarchical Rate Substitution Model
 *
 * @author Jeff Thorne
 * @author Tae-Kun Seo
 * @author Sangchul Choi
 * @author Xiang Ji
 * @author Marc A. Suchard
 */
public class HierarchicalSubstitutionModelParser extends AbstractXMLObjectParser {

    public static final String HIERARCHICAL_SUBSTITUTION_MODEL = "hierarchicalSubstitutionModel";
    public static final String CHARACTER_TREE = "characterTree";
    public static final String RATES_PARAMETER = "ratesParameter";
    public static final String FROM_NEWICK = "fromNewick";
    public static final String KAPPA = "kappa";
    public static final String KAPPA1 = "kappa1";
    public static final String KAPPA2 = "kappa2";
    public static final String CHARACTER_TREE_NEWICK = "characterTreeNewick";
    public static final String RATES_FROM = "ratesFrom";
    public static final String EQUAL_RATES = "equalRates";
    public static final String AGGREGATE = "aggregate";
    public static final String EIGEN_SYSTEM = "eigenSystem";

    @Override
    public Object parseXMLObject(XMLObject xo) throws XMLParseException {
        final SubstitutionModel borrowed = xo.hasChildNamed(RATES_FROM)
                ? (SubstitutionModel) xo.getElementFirstChild(RATES_FROM) : null;
        FrequencyModel freqModel = xo.hasChildNamed(FrequencyModelParser.FREQUENCIES)
                ? (FrequencyModel) xo.getElementFirstChild(FrequencyModelParser.FREQUENCIES) : null;
        if (borrowed != null) {
            if (freqModel == null) {
                freqModel = borrowed.getFrequencyModel();
            } else if (freqModel != borrowed.getFrequencyModel()) {
                throw new XMLParseException("hierarchicalSubstitutionModel: the frequency model of ratesFrom's model must "
                        + "be the hierarchicalSubstitutionModel's frequency model (give it by idref, or leave frequencies out)");
            }
        } else if (freqModel == null) {
            throw new XMLParseException("hierarchicalSubstitutionModel: frequencies is required unless ratesFrom gives the model");
        }

        List<String> selectors = new ArrayList<String>();
        for (String name : new String[]{RATES_PARAMETER, KAPPA, KAPPA1, EQUAL_RATES, RATES_FROM}) {
            if (xo.hasChildNamed(name)) {
                selectors.add(name.equals(KAPPA1) ? "kappa1 and kappa2" : name);
            }
        }
        if (selectors.size() > 1) {
            throw new XMLParseException("hierarchicalSubstitutionModel: give at most one of ratesParameter, kappa, "
                    + "kappa1 and kappa2, equalRates, ratesFrom; found " + selectors);
        }
        if (xo.hasChildNamed(KAPPA1) != xo.hasChildNamed(KAPPA2)) {
            throw new XMLParseException("hierarchicalSubstitutionModel: kappa1 and kappa2 must be given together");
        }
        final String selector = selectors.isEmpty() ? null : selectors.get(0);
        for (String name : new String[]{RATES_PARAMETER, EQUAL_RATES}) {
            if (xo.hasChildNamed(name) && xo.getChild(name).hasAttribute("normalised")) {
                throw new XMLParseException("hierarchicalSubstitutionModel: " + name + " no longer takes 'normalised'; "
                        + "the rates are always normalised to one expected substitution per unit time");
            }
        }
        final boolean borrowedEqualRates = borrowed instanceof GeneralSubstitutionModel;
        final boolean nucleotideForm = KAPPA.equals(selector) || "kappa1 and kappa2".equals(selector)
                || (RATES_FROM.equals(selector) && !borrowedEqualRates);
        final boolean anyDataTypeForm = EQUAL_RATES.equals(selector) || borrowedEqualRates;

        try {
            final CharacterTreeModel characterTreeModel = xo.hasChildNamed(CHARACTER_TREE)
                    && xo.getChild(CHARACTER_TREE).getChild(CharacterTreeModel.class) != null
                    ? (CharacterTreeModel) xo.getChild(CHARACTER_TREE).getChild(CharacterTreeModel.class) : null;
            final boolean sampled = characterTreeModel != null && characterTreeModel.getKeep() != null;
            if (sampled && selector != null && !RATES_PARAMETER.equals(selector)) {
                throw new XMLParseException("hierarchicalSubstitutionModel: the topology of the character tree "
                        + characterTreeModel.getId() + " is sampled (keep), so its rates must be given with ratesParameter; "
                        + "found " + selector);
            }
            if (characterTreeModel != null && characterTreeModel.getContraction() != null && !sampled && nucleotideForm) {
                throw new XMLParseException("hierarchicalSubstitutionModel: " + selector + " needs the binary character tree "
                        + "((A,G),(C,T)); the multifurcating tree " + characterTreeModel.getContractedNewick() + " is written "
                        + "with ratesParameter (one rate per internal node, in the post-order of the Newick)");
            }
            if (characterTreeModel != null && xo.hasAttribute(CHARACTER_TREE_NEWICK)) {
                throw new XMLParseException("hierarchicalSubstitutionModel: give characterTree or characterTreeNewick, not both");
            }
            CharacterTreeContraction contraction;
            int[] slotOfInternal = null;
            int contractedInternalCount = 0;
            TreeModel tree;
            if (characterTreeModel != null) {
                contraction = characterTreeModel.getContraction();
                tree = characterTreeModel.getSkeleton();
                if (contraction != null && !sampled) {
                    slotOfInternal = characterTreeModel.getSlotOfInternal();
                    contractedInternalCount = characterTreeModel.getContractedInternalNodeCount();
                }
            } else {
                CharacterTreeContraction.Built multifurcating = multifurcatingTree(xo, freqModel, selector, nucleotideForm,
                        anyDataTypeForm);
                contraction = multifurcating == null ? null : new CharacterTreeContraction(
                        multifurcating.skeleton, freqModel.getDataType(), multifurcating.collapsed, null);
                tree = multifurcating != null ? multifurcating.skeleton
                        : characterTree(xo, freqModel, selector, nucleotideForm, anyDataTypeForm);
                if (multifurcating != null) {
                    slotOfInternal = multifurcating.slotOfInternal;
                    contractedInternalCount = multifurcating.contractedInternalCount;
                }
            }
            final String givenLengths = AbstractHierarchicalRateProvider.setUnitBranchLengths(tree);
            final boolean fromNewick = RATES_PARAMETER.equals(selector)
                    && xo.getChild(RATES_PARAMETER).getAttribute(FROM_NEWICK, false);
            if (fromNewick) {
                setRatesFromNewick(xo, characterTreeModel, tree, freqModel.getDataType(), contraction, slotOfInternal,
                        sampled);
            }
            if (givenLengths != null && !fromNewick) {
                Logger.getLogger("dr.evomodel").info("WARNING: hierarchical substitution model"
                        + (xo.hasId() ? " '" + xo.getId() + "'" : "") + ": the branch lengths of the character tree are ignored; "
                        + givenLengths + " was converted to " + dr.evolution.tree.TreeUtils.newick(tree) + " (all branch lengths 1)");
            }
            HierarchicalSubstitutionModel.HierarchicalRateProvider provider;
            String form;
            if (sampled) {
                Parameter rates = RATES_PARAMETER.equals(selector) ? (Parameter) xo.getElementFirstChild(RATES_PARAMETER)
                        : new Parameter.Default(tree.getInternalNodeCount(), 1.0);
                if (rates.getDimension() == 1 && tree.getInternalNodeCount() > 1) {
                    final double value = rates.getParameterValue(0);
                    rates.setDimension(tree.getInternalNodeCount());
                    for (int i = 0; i < rates.getDimension(); i++) {
                        rates.setParameterValueQuietly(i, value);
                    }
                }
                provider = new HierarchicalSubstitutionModel.HierarchicalRateProvider.Default(rates, contraction, freqModel, true);
                form = "ratesParameter, one raw rate per internal node of the skeleton of the sampled character tree "
                        + characterTreeModel.getId();
            } else if (borrowedEqualRates) {
                provider = contraction != null ? EqualRatesProvider.of((GeneralSubstitutionModel) borrowed, contraction)
                        : EqualRatesProvider.of((GeneralSubstitutionModel) borrowed, tree);
                form = "ratesFrom " + borrowed.getModelName() + " (equal rates)";
            } else if (contraction != null && EQUAL_RATES.equals(selector)) {
                provider = new EqualRatesProvider(contraction, freqModel, true);
                form = "equal rates";
            } else if (contraction != null) {
                final Parameter rates = RATES_PARAMETER.equals(selector) ? (Parameter) xo.getElementFirstChild(RATES_PARAMETER)
                        : new Parameter.Default(contractedInternalCount, 1.0);
                provider = new ContractedRatesProvider(rates, contraction, freqModel, slotOfInternal);
                form = RATES_PARAMETER.equals(selector) ? "ratesParameter, one rate per internal node of the multifurcating tree"
                        : "no selector: one rate 1.0 per internal node of the multifurcating tree";
            } else if (borrowed != null) {
                provider = RelativeRatesProvider.of(borrowed, tree);
                form = "ratesFrom " + (borrowed instanceof HKY ? "HKY (kappa)" : "TN93 (kappa1, kappa2)");
            } else if (KAPPA.equals(selector)) {
                provider = RelativeRatesProvider.hky((Parameter) xo.getElementFirstChild(KAPPA), freqModel, tree);
                form = "HKY (kappa)";
            } else if (nucleotideForm) {
                provider = RelativeRatesProvider.tn93((Parameter) xo.getElementFirstChild(KAPPA1),
                        (Parameter) xo.getElementFirstChild(KAPPA2), freqModel, tree);
                form = "TN93 (kappa1, kappa2)";
            } else if (EQUAL_RATES.equals(selector)) {
                provider = new EqualRatesProvider(tree, freqModel, true);
                form = "equal rates";
            } else if (RATES_PARAMETER.equals(selector)) {
                provider = new HierarchicalSubstitutionModel.HierarchicalRateProvider.Default(
                        (Parameter) xo.getElementFirstChild(RATES_PARAMETER), tree, freqModel, true);
                form = "ratesParameter";
            } else {
                provider = new HierarchicalSubstitutionModel.HierarchicalRateProvider.Default(
                        new Parameter.Default(tree.getInternalNodeCount(), 1.0), tree, freqModel, true);
                form = "no selector: Default with all rates 1.0";
            }
            if (fromNewick) {
                form += ", starting values from the branch lengths of the Newick: " + java.util.Arrays.toString(
                        ((Parameter) xo.getElementFirstChild(RATES_PARAMETER)).getParameterValues());
            }
            HierarchicalSubstitutionModel model = new HierarchicalSubstitutionModel(HIERARCHICAL_SUBSTITUTION_MODEL,
                    provider, freqModel);
            model.setEigenSystemType(HierarchicalSubstitutionModel.EigenSystemType.parse(
                    xo.getAttribute(EIGEN_SYSTEM, "analytical")));
            model.setAggregation(HierarchicalSubstitutionModel.Aggregation.parse(xo.getAttribute(AGGREGATE, "auto")));
            if (characterTreeModel != null) {
                characterTreeModel.setRateModel(model);
            }
            Logger.getLogger("dr.evomodel").info("Hierarchical substitution model" + (xo.hasId() ? " '" + xo.getId() + "'" : "")
                    + ": " + form + "; aggregation " + model.getAggregation().name().toLowerCase()
                    + "; eigensystem " + model.getEigenSystemType().name().toLowerCase(java.util.Locale.ROOT)
                    + "; character tree " + (contraction == null ? "clades " + clades(tree, freqModel)
                    : contraction.contractedNewick(null) + " (multifurcating; clades "
                    + clades(tree, freqModel, contraction) + ")"));
            return model;
        } catch (IllegalArgumentException e) {
            throw new XMLParseException(!xo.hasId() ? e.getMessage()
                    : "hierarchicalSubstitutionModel '" + xo.getId() + "': " + e.getMessage());
        }
    }

    /**
     * Fills ratesParameter from the branch lengths of the character tree's Newick: the rate of an internal node is the
     * length of the branches to its children, as in the tree log of a characterTreeModel. When the topology is sampled,
     * the rates are divided by the root's, whose raw rate is 1 by convention.
     */
    private static void setRatesFromNewick(XMLObject xo, CharacterTreeModel characterTreeModel, TreeModel tree,
                                           DataType dataType, CharacterTreeContraction contraction, int[] slotOfInternal,
                                           boolean sampled) throws XMLParseException {
        final String where = "hierarchicalSubstitutionModel: fromNewick ";
        final String newick = characterTreeModel != null ? characterTreeModel.getInputNewick()
                : xo.hasAttribute(CHARACTER_TREE_NEWICK) ? xo.getStringAttribute(CHARACTER_TREE_NEWICK) : null;
        if (newick == null) {
            throw new XMLParseException(where + "needs characterTreeNewick or a characterTreeModel; the heights of a "
                    + "treeModel are not rates");
        }
        Object raw = xo.getChild(RATES_PARAMETER).getRawChild(0);
        if (raw instanceof Reference) {
            raw = ((Reference) raw).getReferenceObject();
        }
        if (raw instanceof XMLObject && ((XMLObject) raw).hasAttribute("value")) {
            throw new XMLParseException(where + "sets the values of ratesParameter; remove its value attribute, or remove "
                    + "fromNewick to use the values given");
        }
        final Map<BitSet, Double> rateOfClade = ratesOfNewick(newick, dataType, where);
        final int tips = tree.getExternalNodeCount();
        final int rootNumber = tree.getRoot().getNumber();
        final Parameter rates = (Parameter) xo.getElementFirstChild(RATES_PARAMETER);
        final double[] values = new double[slotOfInternal != null ? rateOfClade.size() : tree.getInternalNodeCount()];
        double scale = 1.0;
        if (sampled) {
            scale = rateOfClade.get(cladeOf(tree, tree.getNode(rootNumber), dataType));
            if (!(scale > 0.0)) {
                throw new XMLParseException(where + "needs a positive root rate when the topology is sampled: " + newick);
            }
        }
        for (int i = 0; i < tree.getInternalNodeCount(); i++) {
            final int node = tips + i;
            final int slot = slotOfInternal != null ? slotOfInternal[i] : i;
            if (slot < 0) {
                continue;
            }
            final boolean collapsed = contraction != null && contraction.isCollapsed(node);
            values[slot] = collapsed ? 1.0 : rateOfClade.get(cladeOf(tree, tree.getNode(node), dataType)) / scale;
        }
        if (rates.getDimension() != values.length) {
            rates.setDimension(values.length);
        }
        final XMLObject given = raw instanceof XMLObject ? (XMLObject) raw : null;
        final double lower = limit(given, "lower", Double.NEGATIVE_INFINITY, where);
        final double upper = limit(given, "upper", Double.POSITIVE_INFINITY, where);
        for (int i = 0; i < values.length; i++) {
            if (values[i] < lower || values[i] > upper) {
                throw new XMLParseException(where + "gives the rate " + values[i] + ", outside the bounds of ratesParameter: "
                        + newick);
            }
            rates.setParameterValueQuietly(i, values[i]);
        }
        if (given != null && !given.hasAttribute("dimension")
                && (given.hasAttribute("lower") || given.hasAttribute("upper"))) {
            // a parameter element without a value drops its bounds
            rates.addBounds(new Parameter.DefaultBounds(upper, lower, values.length));
        }
    }

    private static double limit(XMLObject parameter, String name, double none, String where) throws XMLParseException {
        if (parameter == null || !parameter.hasAttribute(name)) {
            return none;
        }
        final double[] limits = parameter.getDoubleArrayAttribute(name);
        if (limits.length != 1) {
            throw new XMLParseException(where + "takes one " + name + " bound for all rates");
        }
        return limits[0];
    }

    private static Map<BitSet, Double> ratesOfNewick(String newick, DataType dataType, String where) throws XMLParseException {
        if (newick.matches("(?s).*\\[&[^\\]]*rate=\\s*-.*")) {
            throw new XMLParseException(where + "cannot read a negative rate, because a branch length has no sign; give the "
                    + "rates in ratesParameter: " + newick);
        }
        final String plain = newick.replaceAll("\\[[^\\]]*\\]", "").replaceAll("\\)[^()]*$", ");");
        final Tree written;
        try {
            written = new NewickImporter(plain).importTree(null);
        } catch (Exception e) {
            throw new XMLParseException(where + "cannot read " + newick + ": " + e.getMessage());
        }
        if (plain.length() - plain.replace(":", "").length() != written.getNodeCount() - 1) {
            throw new XMLParseException(where + "needs a length on every branch below the root: " + newick);
        }
        double max = 0.0;
        for (int i = 0; i < written.getNodeCount(); i++) {
            if (!written.isRoot(written.getNode(i))) {
                final double length = written.getBranchLength(written.getNode(i));
                if (!(length >= 0.0) || Double.isInfinite(length)) {
                    throw new XMLParseException(where + "needs finite branch lengths of 0 or more; found " + length + " in "
                            + newick);
                }
                max = Math.max(max, length);
            }
        }
        if (max == 0.0) {
            throw new XMLParseException(where + "needs at least one branch length above 0: " + newick);
        }
        final Map<BitSet, Double> rateOfClade = new HashMap<BitSet, Double>();
        for (int i = 0; i < written.getInternalNodeCount(); i++) {
            final NodeRef node = written.getInternalNode(i);
            final double rate = written.getBranchLength(written.getChild(node, 0));
            for (int c = 1; c < written.getChildCount(node); c++) {
                final double other = written.getBranchLength(written.getChild(node, c));
                if (Math.abs(other - rate) > 1e-9 * max) {
                    throw new XMLParseException(where + "needs equal lengths on the branches below one node, because they are "
                            + "that node's rate; found " + rate + " and " + other + " in " + newick);
                }
            }
            rateOfClade.put(cladeOf(written, node, dataType), rate);
        }
        return rateOfClade;
    }

    private static BitSet cladeOf(Tree tree, NodeRef node, DataType dataType) {
        final BitSet states = new BitSet();
        if (tree.isExternal(node)) {
            states.set(AbstractHierarchicalRateProvider.stateOfCode(dataType, tree.getTaxonId(node.getNumber())));
        } else {
            for (int c = 0; c < tree.getChildCount(node); c++) {
                states.or(cladeOf(tree, tree.getChild(node, c), dataType));
            }
        }
        return states;
    }

    /**
     * The skeleton of a multifurcating character tree: from a multifurcating characterTreeNewick, or the star (F81's
     * own tree) for equalRates and equal-rates ratesFrom without a character tree. Null otherwise.
     */
    private static CharacterTreeContraction.Built multifurcatingTree(XMLObject xo, FrequencyModel freqModel, String selector,
                                                                     boolean nucleotideForm, boolean anyDataTypeForm)
            throws XMLParseException {
        final boolean hasTree = xo.hasChildNamed(CHARACTER_TREE);
        final boolean hasNewick = xo.hasAttribute(CHARACTER_TREE_NEWICK);
        final String newick;
        if (hasNewick && !hasTree) {
            newick = xo.getStringAttribute(CHARACTER_TREE_NEWICK);
            if (!CharacterTreeContraction.isMultifurcating(newick)) {
                return null;
            }
            if (nucleotideForm) {
                throw new XMLParseException("hierarchicalSubstitutionModel: " + selector + " needs the binary character tree "
                        + "((A,G),(C,T)); the multifurcating tree " + newick + " is a special case of the hierarchical model "
                        + "that is written with ratesParameter (one rate per internal node, in the post-order of the Newick)");
            }
        } else if (!hasNewick && !hasTree && anyDataTypeForm) {
            newick = CharacterTreeContraction.starNewick(freqModel.getDataType());
        } else {
            if (hasTree) {
                warnIfMultifurcating(xo);
            }
            return null;
        }
        final CharacterTreeContraction.Built built = CharacterTreeContraction.build("characterTree", newick,
                freqModel.getDataType(), true, null);
        return built.isMultifurcating() ? built : null;
    }

    private static void warnIfMultifurcating(XMLObject xo) throws XMLParseException {
        final XMLObject cxo = xo.getChild(CHARACTER_TREE);
        if (cxo == null || cxo.getChildCount() == 0) {
            return;
        }
        Object raw = cxo.getRawChild(0);
        if (raw instanceof Reference) {
            raw = ((Reference) raw).getReferenceObject();
        }
        if (!(raw instanceof XMLObject)) {
            return;
        }
        final Object source = ((XMLObject) raw).getChild(dr.evolution.tree.Tree.class);
        if (!(source instanceof dr.evolution.tree.Tree) || source instanceof TreeModel) {
            return;
        }
        final dr.evolution.tree.Tree written = (dr.evolution.tree.Tree) source;
        for (int i = 0; i < written.getInternalNodeCount(); i++) {
            if (written.getChildCount(written.getInternalNode(i)) > 2) {
                Logger.getLogger("dr.evomodel").info("WARNING: hierarchical substitution model"
                        + (xo.hasId() ? " '" + xo.getId() + "'" : "") + ": the treeModel under characterTree resolves the "
                        + "multifurcation of " + dr.evolution.tree.TreeUtils.newick(written) + " into a binary tree with "
                        + "invented clades; use characterTreeNewick or characterTreeModel to keep a multifurcating character tree");
                return;
            }
        }
    }

    private static TreeModel characterTree(XMLObject xo, FrequencyModel freqModel, String selector,
                                           boolean nucleotideForm, boolean anyDataTypeForm) throws XMLParseException {
        final boolean hasTree = xo.hasChildNamed(CHARACTER_TREE);
        final boolean hasNewick = xo.hasAttribute(CHARACTER_TREE_NEWICK);
        if (hasTree && hasNewick) {
            throw new XMLParseException("hierarchicalSubstitutionModel: give characterTree or characterTreeNewick, not both");
        }
        if (hasTree) {
            return (TreeModel) xo.getElementFirstChild(CHARACTER_TREE);
        }
        if (hasNewick) {
            return AbstractHierarchicalRateProvider.characterTree(xo.getStringAttribute(CHARACTER_TREE_NEWICK));
        }
        if (nucleotideForm) {
            if (!(freqModel.getDataType() instanceof Nucleotides)) {
                throw new XMLParseException("hierarchicalSubstitutionModel: " + selector + " needs a nucleotide frequency model; found "
                        + freqModel.getDataType().getDescription());
            }
            return AbstractHierarchicalRateProvider.defaultCharacterTree(freqModel.getDataType());
        }
        if (anyDataTypeForm) {
            return AbstractHierarchicalRateProvider.defaultCharacterTree(freqModel.getDataType());
        }
        throw new XMLParseException("hierarchicalSubstitutionModel: characterTree is required with " + (selector == null ? "no rate selector" : selector)
                + " on data type " + freqModel.getDataType().getDescription());
    }

    private static String clades(TreeModel tree, FrequencyModel freqModel) {
        StringBuilder sb = new StringBuilder();
        for (int i = 0; i < tree.getInternalNodeCount(); i++) {
            List<String> codes = new ArrayList<String>();
            collectCodes(tree, tree.getInternalNode(i), freqModel, codes);
            java.util.Collections.sort(codes);
            if (sb.length() > 0) {
                sb.append(' ');
            }
            sb.append('{');
            for (int k = 0; k < codes.size(); k++) {
                sb.append(k > 0 ? "," : "").append(codes.get(k));
            }
            sb.append('}');
        }
        return sb.toString();
    }

    private static String clades(TreeModel tree, FrequencyModel freqModel, CharacterTreeContraction contraction) {
        StringBuilder sb = new StringBuilder();
        for (int node : contraction.getKeptInternalNodes()) {
            List<String> codes = new ArrayList<String>();
            collectCodes(tree, tree.getNode(node), freqModel, codes);
            java.util.Collections.sort(codes);
            if (sb.length() > 0) {
                sb.append(' ');
            }
            sb.append('{');
            for (int k = 0; k < codes.size(); k++) {
                sb.append(k > 0 ? "," : "").append(codes.get(k));
            }
            sb.append('}');
        }
        return sb.toString();
    }

    private static void collectCodes(TreeModel tree, dr.evolution.tree.NodeRef node, FrequencyModel freqModel,
                                     List<String> codes) {
        if (tree.isExternal(node)) {
            codes.add(tree.getTaxonId(node.getNumber()));
        } else {
            for (int i = 0; i < tree.getChildCount(node); i++) {
                collectCodes(tree, tree.getChild(node, i), freqModel, codes);
            }
        }
    }

    @Override
    public XMLSyntaxRule[] getSyntaxRules() {
        return rules;
    }

    private final XMLSyntaxRule[] rules = {
            AttributeRule.newStringRule(CHARACTER_TREE_NEWICK, true),
            AttributeRule.newStringRule(AGGREGATE, true),
            AttributeRule.newStringRule(EIGEN_SYSTEM, true),
            new ElementRule(FrequencyModelParser.FREQUENCIES,
                    new XMLSyntaxRule[]{new ElementRule(FrequencyModel.class)}, true),
            new ElementRule(RATES_FROM,
                    new XMLSyntaxRule[]{new ElementRule(SubstitutionModel.class)}, true),
            new ElementRule(CHARACTER_TREE,
                    new XMLSyntaxRule[]{new XORRule(new ElementRule(TreeModel.class),
                            new ElementRule(CharacterTreeModel.class))}, true),
            new ElementRule(RATES_PARAMETER,
                    new XMLSyntaxRule[]{AttributeRule.newBooleanRule(FROM_NEWICK, true), new ElementRule(Parameter.class)}, true),
            new ElementRule(EQUAL_RATES, new XMLSyntaxRule[]{}, true),
            new ElementRule(KAPPA,
                    new XMLSyntaxRule[]{new ElementRule(Parameter.class)}, true),
            new ElementRule(KAPPA1,
                    new XMLSyntaxRule[]{new ElementRule(Parameter.class)}, true),
            new ElementRule(KAPPA2,
                    new XMLSyntaxRule[]{new ElementRule(Parameter.class)}, true)
    };

    @Override
    public String getParserDescription() {
        return "A hierarchical substitution model with an analytical (default) or numerical eigensystem.";
    }

    @Override
    public Class getReturnType() {
        return HierarchicalSubstitutionModel.class;
    }

    @Override
    public String getParserName() {
        return HIERARCHICAL_SUBSTITUTION_MODEL;
    }

    /**
     * The plugin's aggregation setting is per instance, so every hierarchical substitution model of one
     * TreeDataLikelihood must have the same aggregate attribute.
     */
    public static void checkOneAggregation(List<BranchModel> branchModels, String likelihoodId) throws XMLParseException {
        HierarchicalSubstitutionModel first = null;
        for (BranchModel branchModel : branchModels) {
            for (SubstitutionModel model : branchModel.getSubstitutionModels()) {
                if (!(model instanceof HierarchicalSubstitutionModel)) {
                    continue;
                }
                HierarchicalSubstitutionModel hierarchical = (HierarchicalSubstitutionModel) model;
                if (first == null) {
                    first = hierarchical;
                } else if (hierarchical.getAggregation() != first.getAggregation()) {
                    throw new XMLParseException("TreeDataLikelihood '" + likelihoodId + "': its hierarchical substitution models must "
                            + "have the same aggregate setting; '" + first.getId() + "' has "
                            + first.getAggregation().name().toLowerCase() + " and '" + hierarchical.getId() + "' has "
                            + hierarchical.getAggregation().name().toLowerCase());
                }
            }
        }
    }

    /**
     * With aggregation forced on and a 4-state character tree, returns the patterns ordered by aggregated block (a
     * {@link HierarchicalRateAggregatedPattern}), so BEAGLE can run each block with one reduced kernel; otherwise
     * returns the patterns unchanged. The order follows the first hierarchical model's character tree at parse time.
     */
    public static PatternList aggregatedPatterns(PatternList patterns, BranchModel branchModel) {
        for (SubstitutionModel model : branchModel.getSubstitutionModels()) {
            if (!(model instanceof HierarchicalSubstitutionModel)) {
                continue;
            }
            HierarchicalSubstitutionModel hierarchical = (HierarchicalSubstitutionModel) model;
            if (hierarchical.getAggregation() != HierarchicalSubstitutionModel.Aggregation.ON
                    || patterns.getStateCount() != 4 || patterns.areUncertain()) {
                return patterns;
            }
            HierarchicalRateAggregatedPattern sorted =
                    new HierarchicalRateAggregatedPattern(patterns, hierarchical.getBeagleModelTriples());
            sorted.setId(patterns.getId());
            int[] sizes = sorted.getBlockSizes();
            Logger.getLogger("dr.evomodel").info("    Patterns ordered by aggregated block: " + sizes[0] + " + "
                    + sizes[1] + " (full and all-missing) + " + sizes[2]);
            return sorted;
        }
        return patterns;
    }
}
