/*
 * CharacterTreeExchangeSPR.java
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

package dr.evomodel.operators;

import dr.evolution.tree.NodeRef;
import dr.evomodel.substmodel.AbstractHierarchicalRateProvider;
import dr.evomodel.substmodel.CharacterTreeModel;
import dr.evomodel.substmodel.FrequencyModel;
import dr.evomodel.tree.DefaultTreeModel;
import dr.inference.distribution.ParametricDistributionModel;
import dr.inference.model.Parameter;
import dr.inference.operators.SimpleMCMCOperator;
import dr.math.MathUtils;

import java.util.ArrayList;
import java.util.List;

/**
 * The subtree prune and regraft of CharacterTreeSPR (same choice of the pruned node i, with parent p and sibling s, and
 * of the target j) that also changes the raw rates, so that the exchangeabilities of the states outside i's subtree stay
 * the same. With x_v = lambda_v / Pi_v, the exchangeability of two states is the sum of x_v over the kept clades that
 * hold both. Pruning: s absorbs x_p; regrafting: p takes a uniform fraction of x_j; every other clade that loses or
 * gains i keeps its x_v. Where s (or j) is a state or collapsed, lambda_p is dropped (or drawn) instead, with the density
 * h = w Exp(mean z m) + (1 - w) f of CharacterTreeKeepFlip (f the slab, m its mean); if s (or j) is a collapsed clade,
 * this changes the exchangeabilities inside it. If p is collapsed only the rescaling applies. The move is its own reverse, with s as the target; the returned log Hastings ratio holds the
 * densities of the draws and the Jacobian. The root's rate does not change.
 *
 * @author Xiang Ji
 * @author Marc A. Suchard
 */
public class CharacterTreeExchangeSPR extends SimpleMCMCOperator {

    public static final String CHARACTER_TREE_EXCHANGE_SPR = "characterTreeExchangeSPR";

    private final CharacterTreeModel characterTree;
    private final DefaultTreeModel skeleton;
    private final Parameter rates;
    private final FrequencyModel frequencies;
    private final ParametricDistributionModel slab;
    private final double nearZeroWeight;
    private final double nearZeroScale;
    private final int stateCount;
    private final int[] stateOfTip;

    public CharacterTreeExchangeSPR(CharacterTreeModel characterTree, Parameter rates, FrequencyModel frequencies,
                                    ParametricDistributionModel slab, double nearZeroWeight, double nearZeroScale,
                                    double weight) {
        if (!characterTree.isVariable()) {
            throw new IllegalArgumentException("the character tree " + characterTree.getId() + " is fixed");
        }
        this.skeleton = characterTree.getSkeleton();
        this.stateCount = skeleton.getExternalNodeCount();
        if (stateCount < 4) {
            throw new IllegalArgumentException("a subtree prune and regraft needs at least 4 states");
        }
        if (rates.getDimension() != skeleton.getInternalNodeCount()) {
            throw new IllegalArgumentException("rates has dimension " + rates.getDimension() + "; the character tree has "
                    + skeleton.getInternalNodeCount() + " internal nodes");
        }
        if (frequencies.getFrequencyCount() != stateCount) {
            throw new IllegalArgumentException("the frequency model has " + frequencies.getFrequencyCount()
                    + " states; the character tree has " + stateCount);
        }
        if (!(nearZeroWeight >= 0.0 && nearZeroWeight <= 1.0) || !(nearZeroScale > 0.0)) {
            throw new IllegalArgumentException("nearZeroWeight must be in [0, 1] and nearZeroScale positive");
        }
        this.characterTree = characterTree;
        this.rates = rates;
        this.frequencies = frequencies;
        this.slab = slab;
        this.nearZeroWeight = nearZeroWeight;
        this.nearZeroScale = nearZeroScale;
        this.stateOfTip = new int[stateCount];
        for (int i = 0; i < stateCount; i++) {
            stateOfTip[i] = AbstractHierarchicalRateProvider.stateOfCode(characterTree.getDataType(), skeleton.getTaxonId(i));
        }
        setWeight(weight);
    }

    @Override
    public String getOperatorName() {
        return CHARACTER_TREE_EXCHANGE_SPR + "(" + characterTree.getId() + ")";
    }

    private void mark(NodeRef node, boolean[] inside) {
        inside[node.getNumber()] = true;
        for (int c = 0; c < skeleton.getChildCount(node); c++) {
            mark(skeleton.getChild(node, c), inside);
        }
    }

    private double mass(NodeRef node) {
        if (skeleton.isExternal(node)) {
            return frequencies.getFrequency(stateOfTip[node.getNumber()]);
        }
        double sum = 0.0;
        for (int c = 0; c < skeleton.getChildCount(node); c++) {
            sum += mass(skeleton.getChild(node, c));
        }
        return sum;
    }

    private double rate(NodeRef node) {
        return rates.getParameterValue(node.getNumber() - stateCount);
    }

    private void setRate(NodeRef node, double value) {
        rates.setParameterValue(node.getNumber() - stateCount, value);
    }

    private boolean isKept(NodeRef node) {
        return !skeleton.isExternal(node) && !characterTree.isCollapsed(node.getNumber());
    }

    private NodeRef siblingOf(NodeRef node) {
        final NodeRef parent = skeleton.getParent(node);
        return skeleton.getChild(parent, 0) == node ? skeleton.getChild(parent, 1) : skeleton.getChild(parent, 0);
    }

    private double logDrawDensity(double x) {
        final double nearZeroMean = nearZeroScale * slab.mean();
        return Math.log(nearZeroWeight * Math.exp(-x / nearZeroMean) / nearZeroMean + (1.0 - nearZeroWeight) * slab.pdf(x));
    }

    private double drawRate() {
        return MathUtils.nextDouble() < nearZeroWeight
                ? MathUtils.nextExponential(1.0 / (nearZeroScale * slab.mean()))
                : slab.quantile(MathUtils.nextDouble());
    }

    /**
     * The nodes that may be pruned: those whose parent is not the root.
     */
    public List<NodeRef> getCandidates() {
        final NodeRef root = skeleton.getRoot();
        final List<NodeRef> candidates = new ArrayList<NodeRef>();
        for (int n = 0; n < skeleton.getNodeCount(); n++) {
            final NodeRef node = skeleton.getNode(n);
            if (node != root && skeleton.getParent(node) != root) {
                candidates.add(node);
            }
        }
        return candidates;
    }

    /**
     * The targets of i: the nodes outside its subtree other than its parent, its sibling and the root.
     */
    public List<NodeRef> getTargets(NodeRef i) {
        final boolean[] excluded = new boolean[skeleton.getNodeCount()];
        mark(i, excluded);
        excluded[skeleton.getParent(i).getNumber()] = true;
        excluded[siblingOf(i).getNumber()] = true;
        excluded[skeleton.getRoot().getNumber()] = true;
        final List<NodeRef> targets = new ArrayList<NodeRef>();
        for (int n = 0; n < skeleton.getNodeCount(); n++) {
            if (!excluded[n]) {
                targets.add(skeleton.getNode(n));
            }
        }
        return targets;
    }

    /**
     * Whether regrafting above j splits the rate of j (true) or draws a new one (false).
     */
    public boolean splitsRate(NodeRef j) {
        return isKept(j);
    }

    @Override
    public double doOperation() {
        final List<NodeRef> candidates = getCandidates();
        final NodeRef i = candidates.get(MathUtils.nextInt(candidates.size()));
        final List<NodeRef> targets = getTargets(i);
        final NodeRef j = targets.get(MathUtils.nextInt(targets.size()));
        double draw = 0.0;
        if (isKept(skeleton.getParent(i))) {
            draw = splitsRate(j) ? MathUtils.nextDouble() : drawRate();
        }
        return move(i, j, draw);
    }

    /**
     * Prunes i with its parent p and regrafts them above j.
     *
     * @param draw if p is kept, the fraction of x_j that p takes (when splitsRate(j)) or the new raw rate of p; not used
     *             if p is collapsed
     * @return the log Hastings ratio
     */
    public double move(NodeRef i, NodeRef j, double draw) {
        final NodeRef root = skeleton.getRoot();
        final NodeRef p = skeleton.getParent(i);
        final NodeRef s = siblingOf(i);
        final NodeRef grandparent = skeleton.getParent(p);
        final boolean keptParent = isKept(p);
        final double massI = mass(i);
        double logRatio = 0.0;

        for (NodeRef v = grandparent; v != root; v = skeleton.getParent(v)) {
            if (isKept(v)) {
                final double before = mass(v);
                logRatio += rescale(v, (before - massI) / before);
            }
        }
        if (keptParent) {
            if (isKept(s)) {
                final double massP = mass(p);
                final double massS = mass(s);
                final double absorbed = rate(s) + rate(p) * massS / massP;
                setRate(s, absorbed);
                logRatio -= Math.log(massP * absorbed / massS);
            } else {
                logRatio += logDrawDensity(rate(p));
            }
        }

        skeleton.beginTreeEdit();
        skeleton.removeChild(p, s);
        skeleton.removeChild(grandparent, p);
        skeleton.addChild(grandparent, s);
        final NodeRef jParent = skeleton.getParent(j);
        skeleton.removeChild(jParent, j);
        skeleton.addChild(jParent, p);
        skeleton.addChild(p, j);
        characterTree.resetUnitHeightsQuietly();
        skeleton.endTreeEdit();

        if (keptParent) {
            if (isKept(j)) {
                final double massP = mass(p);
                final double xj = rate(j) / mass(j);
                setRate(p, draw * xj * massP);
                setRate(j, (1.0 - draw) * rate(j));
                logRatio += Math.log(massP * xj);
            } else {
                setRate(p, draw);
                logRatio -= logDrawDensity(draw);
            }
        }
        for (NodeRef v = skeleton.getParent(p); v != root; v = skeleton.getParent(v)) {
            if (isKept(v)) {
                final double after = mass(v);
                logRatio += rescale(v, after / (after - massI));
            }
        }
        return logRatio;
    }

    private double rescale(NodeRef v, double factor) {
        setRate(v, rate(v) * factor);
        return Math.log(factor);
    }
}
