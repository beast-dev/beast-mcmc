/*
 * CharacterTreeExchangeSPRTest.java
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

package test.dr.evomodel.operators;

import dr.evolution.datatype.GeneralDataType;
import dr.evolution.tree.NodeRef;
import dr.evomodel.operators.CharacterTreeExchangeSPR;
import dr.evomodel.operators.CharacterTreeKeepFlip;
import dr.evomodel.substmodel.CharacterTreeModel;
import dr.evomodel.substmodel.CharacterTreePrior;
import dr.evomodel.substmodel.CharacterTreeStatistic;
import dr.evomodel.substmodel.FrequencyModel;
import dr.evomodel.substmodel.HierarchicalSubstitutionModel;
import dr.evomodel.tree.DefaultTreeModel;
import dr.inference.distribution.ExponentialDistributionModel;
import dr.inference.model.Parameter;
import dr.math.MathUtils;
import junit.framework.TestCase;

import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * The exchangeability-preserving subtree prune and regraft: its reverse, what it leaves unchanged, a rejected move, and
 * prior-only chains.
 *
 * @author Xiang Ji
 * @author Marc A. Suchard
 */
public class CharacterTreeExchangeSPRTest extends TestCase {

    private static final class Setup {
        final GeneralDataType type;
        final CharacterTreeModel tree;
        final DefaultTreeModel skeleton;
        final Parameter keep = new Parameter.Default(1);
        final Parameter rates;
        final FrequencyModel frequencies;
        final HierarchicalSubstitutionModel model;
        final ExponentialDistributionModel slab = new ExponentialDistributionModel(new Parameter.Default(1, 1.0));
        final CharacterTreeExchangeSPR move;
        final int states;
        final int rootSlot;

        Setup(String newick, String[] codes, double[] pi) {
            type = new GeneralDataType(codes);
            states = codes.length;
            tree = new CharacterTreeModel("characterTree", newick, type, true, keep);
            skeleton = tree.getSkeleton();
            rates = new Parameter.Default(states - 1, 1.0);
            frequencies = new FrequencyModel(type, new Parameter.Default(pi));
            model = new HierarchicalSubstitutionModel("hrate", new HierarchicalSubstitutionModel.HierarchicalRateProvider
                    .Default(rates, tree.getContraction(), frequencies, true), frequencies);
            move = new CharacterTreeExchangeSPR(tree, rates, frequencies, slab, 0.5, 0.1, 1.0);
            rootSlot = skeleton.getRoot().getNumber() - states;
        }

        void randomize(double keepProbability) {
            for (int k = 0; k < states - 1; k++) {
                if (k != rootSlot) {
                    rates.setParameterValue(k, MathUtils.nextExponential(1.0));
                    keep.setParameterValue(k, MathUtils.nextDouble() < keepProbability ? 1.0 : 0.0);
                }
            }
        }

        boolean kept(NodeRef node) {
            return !skeleton.isExternal(node) && !tree.isCollapsed(node.getNumber());
        }

        double[] exchangeabilities() {
            final double[] q = new double[states * states];
            model.getInfinitesimalMatrix(q);
            for (int a = 0; a < states; a++) {
                for (int b = 0; b < states; b++) q[a * states + b] /= frequencies.getFrequency(b);
            }
            return q;
        }

        double mass(NodeRef node) {
            if (skeleton.isExternal(node)) {
                return frequencies.getFrequency(type.getState(skeleton.getTaxonId(node.getNumber())));
            }
            return mass(skeleton.getChild(node, 0)) + mass(skeleton.getChild(node, 1));
        }

        void fill(NodeRef node, boolean[] inside) {
            if (skeleton.isExternal(node)) {
                inside[type.getState(skeleton.getTaxonId(node.getNumber()))] = true;
            } else {
                fill(skeleton.getChild(node, 0), inside);
                fill(skeleton.getChild(node, 1), inside);
            }
        }
    }

    private static Setup eight() {
        return new Setup("(((a,b),(c,(d,e))),(f,(g,h)));", new String[]{"a", "b", "c", "d", "e", "f", "g", "h"},
                new double[]{0.05, 0.2, 0.1, 0.15, 0.08, 0.12, 0.17, 0.13});
    }

    private static NodeRef sibling(DefaultTreeModel tree, NodeRef node) {
        final NodeRef p = tree.getParent(node);
        return tree.getChild(p, 0) == node ? tree.getChild(p, 1) : tree.getChild(p, 0);
    }

    public void testReverseMoveAndExchangeabilities() {
        MathUtils.setSeed(1230);
        final Setup x = eight();
        final int[] cases = new int[5];
        int compared = 0;
        for (int rep = 0; rep < 20000; rep++) {
            x.randomize(0.7);
            final List<NodeRef> candidates = x.move.getCandidates();
            final NodeRef i = candidates.get(MathUtils.nextInt(candidates.size()));
            final List<NodeRef> targets = x.move.getTargets(i);
            final NodeRef j = targets.get(MathUtils.nextInt(targets.size()));
            final NodeRef p = x.skeleton.getParent(i);
            final NodeRef s = sibling(x.skeleton, i);
            final boolean keptP = x.kept(p), keptS = x.kept(s), keptJ = x.kept(j);
            cases[!keptP ? 0 : 1 + (keptS ? 0 : 2) + (keptJ ? 0 : 1)]++;
            double back = 0.0;
            if (keptP) {
                final double lambdaP = x.rates.getParameterValue(p.getNumber() - x.states);
                if (keptS) {
                    final double xp = lambdaP / x.mass(p);
                    back = xp / (xp + x.rates.getParameterValue(s.getNumber() - x.states) / x.mass(s));
                } else {
                    back = lambdaP;
                }
            }
            final double[] ratesBefore = x.rates.getParameterValues();
            final double[] exchangeBefore = x.exchangeabilities();
            final String treeBefore = x.tree.getContractedNewick();
            final double draw = x.move.splitsRate(j) ? MathUtils.nextDouble() : MathUtils.nextExponential(1.0);
            final double forward = x.move.move(i, j, draw);

            if (keptP && (keptS || x.skeleton.isExternal(s)) && (keptJ || x.skeleton.isExternal(j))) {
                final double[] after = x.exchangeabilities();
                final boolean[] moved = new boolean[x.states];
                x.fill(i, moved);
                double scale = Double.NaN;
                for (int a = 0; a < x.states; a++) {
                    for (int b = a + 1; b < x.states; b++) {
                        if (!moved[a] && !moved[b]) {
                            final double ratio = after[a * x.states + b] / exchangeBefore[a * x.states + b];
                            if (Double.isNaN(scale)) {
                                scale = ratio;
                            } else {
                                assertEquals("one common scale", 1.0, ratio / scale, 1e-10);
                                compared++;
                            }
                        }
                    }
                }
            }
            assertEquals(candidates.size(), x.move.getCandidates().size());
            assertEquals(targets.size(), x.move.getTargets(i).size());
            assertSame(p, x.skeleton.getParent(i));
            final double reverse = x.move.move(i, s, back);
            assertEquals("the log ratios cancel", 0.0, forward + reverse, 1e-10);
            assertEquals(treeBefore, x.tree.getContractedNewick());
            for (int k = 0; k < ratesBefore.length; k++) {
                assertEquals(1.0, x.rates.getParameterValue(k) / ratesBefore[k], 1e-9);
            }
            x.move.move(i, j, draw);
        }
        for (int c : cases) assertTrue("every case is visited", c > 200);
        assertTrue(compared > 10000);
    }

    public void testRejectedMoveRestoresEverything() {
        MathUtils.setSeed(66);
        final Setup x = eight();
        for (int rep = 0; rep < 3000; rep++) {
            x.randomize(0.8);
            final double[] rates = x.rates.getParameterValues();
            final double[] exchange = x.exchangeabilities();
            final String newick = x.tree.getContractedNewick();
            x.model.storeModelState();
            x.move.doOperation();
            x.exchangeabilities();
            x.model.restoreModelState();
            assertEquals(newick, x.tree.getContractedNewick());
            for (int k = 0; k < rates.length; k++) assertEquals(rates[k], x.rates.getParameterValue(k), 0.0);
            final double[] now = x.exchangeabilities();
            for (int k = 0; k < now.length; k++) assertEquals(exchange[k], now[k], 0.0);
            x.move.doOperation();
        }
    }

    private void priorOnly(int seed, boolean flips) {
        MathUtils.setSeed(seed);
        final Setup x = new Setup("((a,b),((c,d),e));", new String[]{"a", "b", "c", "d", "e"},
                new double[]{0.05, 0.1, 0.15, 0.3, 0.4});
        final CharacterTreePrior prior = new CharacterTreePrior(x.tree, CharacterTreePrior.Type.UNIFORM, 1.0);
        final CharacterTreeKeepFlip flip = new CharacterTreeKeepFlip(x.tree, x.rates, x.slab, 0.5, 0.1, 1.0);
        final Map<String, Integer> counts = new HashMap<String, Integer>();
        final double[] sum = new double[2];
        int kept = 0;
        int n = 0;
        double current = logPrior(x, prior);
        for (int it = 0; it < 1500000; it++) {
            x.model.storeModelState();
            final double hastings = flips && MathUtils.nextInt(3) == 0 ? flip.doOperation() : x.move.doOperation();
            final double proposed = logPrior(x, prior);
            if (Math.log(MathUtils.nextDouble()) < proposed - current + hastings) {
                current = proposed;
                x.model.acceptModelState();
            } else {
                x.model.restoreModelState();
            }
            if (it % 10 == 0) {
                final String t = x.tree.getContractedNewick();
                counts.put(t, counts.containsKey(t) ? counts.get(t) + 1 : 1);
                n++;
                for (int k = 0; k < 4; k++) {
                    if (k != x.rootSlot && x.keep.getParameterValue(k) == 1.0) {
                        final double r = x.rates.getParameterValue(k);
                        sum[0] += r;
                        sum[1] += r * r;
                        kept++;
                    }
                }
            }
        }
        final int trees = flips ? CharacterTreeStatistic.treeList(x.type).size() : 105;
        assertEquals(trees, counts.size());
        double stat = 0.0;
        for (int c : counts.values()) stat += Math.pow(c - (double) n / trees, 2) * trees / n;
        System.out.println("prior only, seed " + seed + ", flips " + flips + ": trees " + trees + " chi-square " + stat
                + " mean rate " + sum[0] / kept + " second moment " + sum[1] / kept);
        assertEquals("mean rate", 1.0, sum[0] / kept, 0.02);
        assertEquals("second moment", 2.0, sum[1] / kept, 0.08);
        assertTrue("chi-square " + stat, stat < (flips ? 309.0 : 154.3) * 1.3);
    }

    private static double logPrior(Setup x, CharacterTreePrior prior) {
        double sum = prior.getLogLikelihood();
        for (int k = 0; k < x.states - 1; k++) {
            if (k != x.rootSlot) sum += x.slab.logPdf(x.rates.getParameterValue(k));
        }
        return sum;
    }

    public void testPriorOnlyBinary() {
        priorOnly(6, false);
    }

    public void testPriorOnlyWithCollapsedNodes() {
        priorOnly(666, true);
    }
}
