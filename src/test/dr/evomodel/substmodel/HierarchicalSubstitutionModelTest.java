/*
 * HierarchicalSubstitutionModelTest.java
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

package test.dr.evomodel.substmodel;

import dr.evolution.datatype.Nucleotides;
import dr.evolution.io.NewickImporter;
import dr.evolution.tree.NodeRef;
import dr.evolution.tree.Tree;
import dr.evomodel.substmodel.EigenDecomposition;
import dr.evomodel.substmodel.FrequencyModel;
import dr.evomodel.substmodel.HierarchicalSubstitutionModel;
import dr.evomodel.tree.DefaultTreeModel;
import dr.evomodel.tree.TreeModel;
import dr.inference.model.Parameter;
import junit.framework.TestCase;

import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.concurrent.FutureTask;
import java.util.function.Consumer;
import java.util.function.Function;

/**
 * @author Xiang Ji
 * @author Marc A. Suchard
 */
public class HierarchicalSubstitutionModelTest extends TestCase {

    private static final int S = 4;

    private static class Built {
        HierarchicalSubstitutionModel model;
        Parameter rates;
        Parameter frequencies;
        TreeModel tree;
    }

    private static String tipSet(Tree tree, NodeRef node) {
        if (tree.isExternal(node)) {
            return tree.getTaxonId(node.getNumber());
        }
        StringBuilder sb = new StringBuilder();
        for (int i = 0; i < tree.getChildCount(node); i++) {
            sb.append(tipSet(tree, tree.getChild(node, i)));
        }
        char[] chars = sb.toString().toCharArray();
        java.util.Arrays.sort(chars);
        return new String(chars);
    }

    private static Built build(String newick, Map<String, Double> rateByClade, double[] pi) throws Exception {
        Tree imported = new NewickImporter(newick).importTree(null);
        TreeModel tree = new DefaultTreeModel("characterTree", imported);
        Parameter rates = new Parameter.Default(tree.getInternalNodeCount(), 0.0);
        for (int i = 0; i < tree.getInternalNodeCount(); i++) {
            NodeRef node = tree.getNode(S + i);
            Double rate = rateByClade.get(tipSet(tree, node));
            rates.setParameterValue(i, rate == null ? 0.0 : rate);
        }
        Parameter frequencies = new Parameter.Default(pi);
        FrequencyModel frequencyModel = new FrequencyModel(Nucleotides.INSTANCE, frequencies);
        Built built = new Built();
        built.model = new HierarchicalSubstitutionModel("hierarchical",
                new HierarchicalSubstitutionModel.HierarchicalRateProvider.Default(rates, tree), frequencyModel);
        built.rates = rates;
        built.frequencies = frequencies;
        built.tree = tree;
        return built;
    }

    private static Map<String, Double> agct(double root, double ag, double ct) {
        Map<String, Double> map = new HashMap<>();
        map.put("ACGT", root);
        map.put("AG", ag);
        map.put("CT", ct);
        return map;
    }

    private static double[] tn93(double[] pi, double lambdaRoot, double lambdaAG, double lambdaCT, double t) {
        final double piR = pi[0] + pi[2], piY = pi[1] + pi[3];
        final double beta = lambdaRoot;
        final double[] classPi = {piR, piY};
        final double[] classAlpha = {lambdaRoot + lambdaAG / piR, lambdaRoot + lambdaCT / piY};
        final int[] cls = {0, 1, 0, 1};
        double[] p = new double[S * S];
        for (int i = 0; i < S; i++) {
            for (int j = 0; j < S; j++) {
                if (cls[i] != cls[j]) {
                    p[i * S + j] = pi[j] * (1.0 - Math.exp(-beta * t));
                } else {
                    int c = cls[i];
                    double piC = classPi[c], piO = classPi[1 - c];
                    double rateC = piC * classAlpha[c] + piO * beta;
                    p[i * S + j] = pi[j] + pi[j] * (piO / piC) * Math.exp(-beta * t)
                            + ((i == j ? 1.0 : 0.0) - pi[j] / piC) * Math.exp(-rateC * t);
                }
            }
        }
        return p;
    }

    private static double[] fromEigen(EigenDecomposition ed, double t) {
        double[] evec = ed.getEigenVectors(), ievc = ed.getInverseEigenVectors(), eval = ed.getEigenValues();
        double[] p = new double[S * S];
        for (int i = 0; i < S; i++)
            for (int j = 0; j < S; j++) {
                double sum = 0.0;
                for (int k = 0; k < S; k++)
                    sum += evec[i * S + k] * Math.exp(eval[k] * t) * ievc[k * S + j];
                p[i * S + j] = sum;
            }
        return p;
    }

    private static double maxAbsDiff(double[] a, double[] b) {
        double d = 0.0;
        for (int i = 0; i < a.length; i++)
            d = Math.max(d, Math.abs(a[i] - b[i]));
        return d;
    }

    public void testWorkedExample() throws Exception {
        Built b = build("((A:1,G:1):1,(C:1,T:1):1);", agct(4, 2, 3), new double[]{0.25, 0.25, 0.25, 0.25});
        double[] p = new double[S * S];
        b.model.getTransitionProbabilities(0.1, p);
        final double d = 0.691986, dCT = 0.665873, ag = 0.143174, ct = 0.169287, tv = 0.082420;
        double[] expected = {d, tv, ag, tv, tv, dCT, tv, ct, ag, tv, d, tv, tv, ct, tv, dCT};
        assertEquals(0.0, maxAbsDiff(p, expected), 1e-6);
    }

    public void testTN93AndStateOrder() throws Exception {
        double[] pi = {0.1, 0.2, 0.3, 0.4};
        for (String newick : new String[]{"((A:1,G:1):1,(C:1,T:1):1);", "((T:1,C:1):1,(G:1,A:1):1);"}) {
            Built b = build(newick, agct(1.3, 0.7, 2.1), pi);
            double[] p = new double[S * S];
            b.model.getTransitionProbabilities(0.37, p);
            assertEquals(newick, 0.0, maxAbsDiff(p, tn93(pi, 1.3, 0.7, 2.1, 0.37)), 1e-14);
        }
    }

    public void testEigenDecompositionAndGenerator() throws Exception {
        double[] pi = {0.1, 0.2, 0.3, 0.4};
        String[] trees = {"((A:1,G:1):1,(C:1,T:1):1);", "((T:1,C:1):1,(G:1,A:1):1);", "(A:1,C:1,G:1,T:1);",
                "(((A:1,C:1):1,G:1):1,T:1);"};
        for (String newick : trees) {
            Map<String, Double> rates = new HashMap<>();
            rates.put("ACGT", 1.1);
            rates.put("AG", 0.6);
            rates.put("CT", 1.7);
            rates.put("AC", 0.9);
            rates.put("ACG", 0.4);
            Built b = build(newick, rates, pi);
            for (double t : new double[]{0.0, 0.05, 0.8, 3.0}) {
                double[] p = new double[S * S];
                b.model.getTransitionProbabilities(t, p);
                assertEquals(newick + " t=" + t, 0.0, maxAbsDiff(p, fromEigen(b.model.getEigenDecomposition(), t)), 1e-13);
            }
            double[] q = new double[S * S];
            b.model.getInfinitesimalMatrix(q);
            EigenDecomposition ed = b.model.getEigenDecomposition();
            double[] qFromEigen = new double[S * S];
            for (int i = 0; i < S; i++)
                for (int j = 0; j < S; j++)
                    for (int k = 0; k < S; k++)
                        qFromEigen[i * S + j] += ed.getEigenVectors()[i * S + k] * ed.getEigenValues()[k]
                                * ed.getInverseEigenVectors()[k * S + j];
            assertEquals(newick + " Q", 0.0, maxAbsDiff(q, qFromEigen), 1e-13);
        }
    }

    public void testModelChangesPropagate() throws Exception {
        Built b = build("((A:1,G:1):1,(C:1,T:1):1);", agct(1.0, 1.0, 1.0), new double[]{0.25, 0.25, 0.25, 0.25});
        double[] before = b.model.getEigenDecomposition().getEigenValues().clone();
        final boolean[] fired = {false};
        b.model.addModelListener(new dr.inference.model.ModelListener() {
            public void modelChangedEvent(dr.inference.model.Model model, Object object, int index) {
                fired[0] = true;
            }
            public void modelRestored(dr.inference.model.Model model) {
            }
        });
        b.rates.setParameterValue(0, 5.0);
        assertTrue("rate change reaches listeners", fired[0]);
        fired[0] = false;
        b.frequencies.setParameterValue(0, 0.4);
        b.frequencies.setParameterValue(1, 0.1);
        assertTrue("frequency change reaches listeners", fired[0]);
        assertTrue("eigen system recomputed", maxAbsDiff(before, b.model.getEigenDecomposition().getEigenValues()) > 0.1);
    }

    public void testBundle() throws Exception {
        Built b = build("((A:1,G:1):1,(C:1,T:1):1);", agct(4, 2, 3), new double[]{0.25, 0.25, 0.25, 0.25});
        final int n = S - 1;
        double[] bundle = new double[b.model.getBundleLength(1)];
        assertEquals(1 + 6 * n + n + S, bundle.length);
        b.model.getBundleHeader(bundle);
        b.model.fillBundleBlock(0.1, bundle, b.model.getBundleHeaderLength());
        assertEquals(65536.0 + n, bundle[0]);

        boolean[] seen = new boolean[2 * S - 1];
        for (int t = 0; t < n; t++) {
            int p = (int) bundle[1 + 3 * t];
            assertTrue(p >= S && !seen[p]);
            for (int c = 1; c <= 2; c++) {
                int child = (int) bundle[1 + 3 * t + c];
                assertTrue("children before parents", child < S || seen[child]);
            }
            seen[p] = true;
            for (int c = 0; c < 3; c++)
                assertEquals(bundle[1 + 3 * t + c], bundle[1 + 3 * n + 3 * (n - 1 - t) + c]);
        }
        assertEquals((double) (2 * S - 2), bundle[1 + 3 * (n - 1)]);

        final int block = 1 + 6 * n;
        double[] hByParent = new double[2 * S - 1];
        for (int m = 0; m < n; m++)
            hByParent[S + m] = bundle[block + m];
        assertEquals(0.329680, hByParent[2 * S - 2], 1e-6);
        double[] internalH = {bundle[block], bundle[block + 1]};
        java.util.Arrays.sort(internalH);
        assertEquals(0.243017, internalH[0], 1e-6);
        assertEquals(0.347469, internalH[1], 1e-6);
        double[] prZ0 = {0.548812, 0.496585, 0.548812, 0.496585};
        for (int x = 0; x < S; x++)
            assertEquals(prZ0[x], bundle[block + n + x], 1e-6);
    }

    public void testSharedFrequencyModel() throws Exception {
        Tree imported = new NewickImporter("((A:1,G:1):1,(C:1,T:1):1);").importTree(null);
        TreeModel tree = new DefaultTreeModel("characterTree", imported);
        double[] pi = {0.1, 0.2, 0.3, 0.4};
        FrequencyModel shared = new FrequencyModel(Nucleotides.INSTANCE, new Parameter.Default(pi));
        FrequencyModel other = new FrequencyModel(Nucleotides.INSTANCE, new Parameter.Default(pi));
        HierarchicalSubstitutionModel.HierarchicalRateProvider normalised =
                new HierarchicalSubstitutionModel.HierarchicalRateProvider.Default(
                        new Parameter.Default(new double[]{1.0, 2.0, 3.0}), tree, shared, true);
        try {
            new HierarchicalSubstitutionModel("hierarchical", normalised, other);
            fail("a provider with another FrequencyModel must be refused");
        } catch (IllegalArgumentException e) {
            assertTrue(e.getMessage(), e.getMessage().contains("share one FrequencyModel"));
        }
        HierarchicalSubstitutionModel model = new HierarchicalSubstitutionModel("hierarchical", normalised);
        assertSame(normalised, model.getRateProvider());

        HierarchicalSubstitutionModel.HierarchicalRateProvider plain =
                new HierarchicalSubstitutionModel.HierarchicalRateProvider.Default(
                        new Parameter.Default(new double[]{1.0, 2.0, 3.0}), tree);
        assertNull(plain.getFrequencyModel());
        assertSame(plain, new HierarchicalSubstitutionModel("hierarchical", plain, other).getRateProvider());
        try {
            new HierarchicalSubstitutionModel("hierarchical", plain);
            fail("a provider without a FrequencyModel needs the three-argument constructor");
        } catch (IllegalArgumentException e) {
            assertTrue(e.getMessage(), e.getMessage().contains("has no FrequencyModel"));
        }
    }

    public void testDefaultRatesParameter() throws Exception {
        Tree imported = new NewickImporter("((A:1,G:1):1,(C:1,T:1):1);").importTree(null);
        TreeModel tree = new DefaultTreeModel("characterTree", imported);
        try {
            new HierarchicalSubstitutionModel.HierarchicalRateProvider.Default(new Parameter.Default(2, 1.0), tree);
            fail("wrong dimension must be refused");
        } catch (IllegalArgumentException e) {
            assertEquals("ratesParameter has dimension 2 but the character tree has 3 internal nodes", e.getMessage());
        }
        Parameter rates = new Parameter.Default(3, 1.0);
        new HierarchicalSubstitutionModel.HierarchicalRateProvider.Default(rates, tree);
        for (int i = 0; i < 3; i++) {
            assertEquals(0.0, rates.getBounds().getLowerLimit(i));
            assertEquals(Double.POSITIVE_INFINITY, rates.getBounds().getUpperLimit(i));
        }
        try {
            new HierarchicalSubstitutionModel.HierarchicalRateProvider.Default(new Parameter.Default(3, 1.0), tree, null, true);
            fail("normalised rates need a FrequencyModel");
        } catch (IllegalArgumentException e) {
            assertTrue(e.getMessage(), e.getMessage().contains("FrequencyModel"));
        }
    }

    public void testNormalisedRates() throws Exception {
        double[] pi = {0.1, 0.2, 0.3, 0.4};
        for (String newick : new String[]{"((A:1,G:1):1,(C:1,T:1):1);", "((T:1,C:1):1,(G:1,A:1):1);",
                "(((A:1,C:1):1,G:1):1,T:1);"}) {
            Built raw = build(newick, agct(1.3, 0.7, 2.1), pi);
            Parameter frequencies = new Parameter.Default(pi);
            FrequencyModel frequencyModel = new FrequencyModel(Nucleotides.INSTANCE, frequencies);
            Parameter scaled = new Parameter.Default(raw.rates.getDimension());
            for (int i = 0; i < scaled.getDimension(); i++)
                scaled.setParameterValue(i, 3.7 * raw.rates.getParameterValue(i));
            HierarchicalSubstitutionModel.HierarchicalRateProvider.Default provider =
                    new HierarchicalSubstitutionModel.HierarchicalRateProvider.Default(scaled, raw.tree, frequencyModel, true);
            HierarchicalSubstitutionModel normalised = new HierarchicalSubstitutionModel("normalised", provider);

            double[] qRaw = new double[S * S], q = new double[S * S];
            raw.model.getInfinitesimalMatrix(qRaw);
            normalised.getInfinitesimalMatrix(q);
            double muRaw = 0.0, mu = 0.0;
            for (int i = 0; i < S; i++) {
                muRaw -= pi[i] * qRaw[i * S + i];
                mu -= pi[i] * q[i * S + i];
            }
            assertEquals(newick, 1.0, mu, 1e-14);
            assertEquals(newick, 3.7 * muRaw, provider.getNormalization(), 1e-13);
            for (int i = 0; i < S * S; i++)
                assertEquals(newick, qRaw[i] / muRaw, q[i], 1e-14);

            scaled.setParameterValue(0, 2.0 * scaled.getParameterValue(0));
            frequencies.setParameterValue(0, 0.15);
            frequencies.setParameterValue(3, 0.35);
            normalised.getInfinitesimalMatrix(q);
            mu = 0.0;
            for (int i = 0; i < S; i++)
                mu -= frequencyModel.getFrequency(i) * q[i * S + i];
            assertEquals(newick + " after changes", 1.0, mu, 1e-14);
        }
    }

    private static HierarchicalSubstitutionModel.HierarchicalRateProvider.Default coneProvider(
            TreeModel tree, Parameter rates, FrequencyModel frequencyModel) {
        return new HierarchicalSubstitutionModel.HierarchicalRateProvider.Default(rates, tree, frequencyModel, false);
    }

    private static int rateIndex(TreeModel tree, String clade) {
        for (int i = 0; i < tree.getInternalNodeCount(); i++)
            if (tipSet(tree, tree.getNode(tree.getExternalNodeCount() + i)).equals(clade))
                return i;
        throw new IllegalArgumentException(clade);
    }

    public void testGeneratorBoundsOnTheDocumentExamples() throws Exception {
        double[] pi = {0.1, 0.2, 0.3, 0.4};
        TreeModel tree = new DefaultTreeModel("characterTree", new NewickImporter("(((A:1,G:1):1,C:1):1,T:1);").importTree(null));
        Parameter rates = new Parameter.Default(3, 0.0);
        FrequencyModel f = new FrequencyModel(Nucleotides.INSTANCE, new Parameter.Default(pi));
        coneProvider(tree, rates, f);
        final int root = rateIndex(tree, "ACGT"), agc = rateIndex(tree, "ACG"), ag = rateIndex(tree, "AG");
        rates.setParameterValue(root, 1.0);
        rates.setParameterValue(agc, -0.3);
        rates.setParameterValue(ag, 0.0);
        assertEquals(-0.2, rates.getBounds().getLowerLimit(ag), 1e-15);
        assertEquals(-0.6, rates.getBounds().getLowerLimit(agc), 1e-15);
        assertEquals(0.5, rates.getBounds().getLowerLimit(root), 1e-15);
        rates.setParameterValue(ag, -0.1);
        assertEquals(-0.45, rates.getBounds().getLowerLimit(agc), 1e-15);
        assertTrue(rates.isWithinBounds());
        rates.setParameterValue(ag, -0.21);
        assertFalse(rates.isWithinBounds());

        TreeModel balanced = new DefaultTreeModel("characterTree", new NewickImporter("((A:1,G:1):1,(C:1,T:1):1);").importTree(null));
        Parameter balancedRates = new Parameter.Default(3, 0.0);
        coneProvider(balanced, balancedRates, f);
        balancedRates.setParameterValue(rateIndex(balanced, "ACGT"), 2.0);
        assertEquals(-0.8, balancedRates.getBounds().getLowerLimit(rateIndex(balanced, "AG")), 1e-15);
        assertEquals(-1.2, balancedRates.getBounds().getLowerLimit(rateIndex(balanced, "CT")), 1e-15);
        balancedRates.setParameterValue(rateIndex(balanced, "CT"), -1.0);
        assertEquals(1.0 / 0.6, balancedRates.getBounds().getLowerLimit(rateIndex(balanced, "ACGT")), 1e-15);
    }

    private static String randomNewick(String[] codes, java.util.Random random) {
        java.util.List<String> pool = new java.util.ArrayList<>();
        for (String code : codes)
            pool.add(code + ":1");
        while (pool.size() > 1) {
            String a = pool.remove(random.nextInt(pool.size()));
            String b = pool.remove(random.nextInt(pool.size()));
            pool.add("(" + a + "," + b + "):1");
        }
        String root = pool.get(0);
        return root.substring(0, root.length() - 2) + ";";
    }

    public void testBoundsMatchTheValidGeneratorCone() throws Exception {
        java.util.Random random = new java.util.Random(20261026);
        dr.evolution.datatype.DataType[] types = {Nucleotides.INSTANCE, dr.evolution.datatype.AminoAcids.INSTANCE};
        int valid = 0, validWithNegative = 0, invalid = 0;
        for (dr.evolution.datatype.DataType type : types) {
            final int n = type.getStateCount();
            String[] codes = new String[n];
            for (int i = 0; i < n; i++)
                codes[i] = type.getCode(i);
            for (int rep = 0; rep < 40; rep++) {
                TreeModel tree = new DefaultTreeModel("characterTree", new NewickImporter(randomNewick(codes, random)).importTree(null));
                double[] pi = new double[n];
                double total = 0.0;
                for (int i = 0; i < n; i++)
                    total += pi[i] = 0.2 + random.nextDouble();
                for (int i = 0; i < n; i++)
                    pi[i] /= total;
                FrequencyModel f = new FrequencyModel(type, new Parameter.Default(pi));
                Parameter rates = new Parameter.Default(n - 1, 0.0);
                HierarchicalSubstitutionModel model = new HierarchicalSubstitutionModel("hierarchical",
                        coneProvider(tree, rates, f));
                for (int draw = 0; draw < 25; draw++) {
                    boolean negative = false;
                    for (int i = 0; i < n - 1; i++) {
                        double r = random.nextDouble() * 2.0 - (i == tree.getRoot().getNumber() - n ? 0.0 : 0.6);
                        rates.setParameterValue(i, r);
                        negative |= r < 0.0;
                    }
                    double[] q = new double[n * n];
                    model.getInfinitesimalMatrix(q);
                    boolean offDiagonalNonNegative = true;
                    for (int i = 0; i < n; i++)
                        for (int j = 0; j < n; j++)
                            if (i != j && q[i * n + j] < -1e-12)
                                offDiagonalNonNegative = false;
                    assertEquals(offDiagonalNonNegative, rates.isWithinBounds());
                    assertEquals(offDiagonalNonNegative, model.isValidGenerator());
                    if (offDiagonalNonNegative) {
                        valid++;
                        if (negative) {
                            validWithNegative++;
                            double[] p = new double[n * n];
                            model.getTransitionProbabilities(0.7, p);
                            for (int i = 0; i < n; i++) {
                                double row = 0.0;
                                for (int j = 0; j < n; j++) {
                                    assertTrue(p[i * n + j] > -1e-12);
                                    row += p[i * n + j];
                                }
                                assertEquals(1.0, row, 1e-12);
                            }
                        }
                    } else {
                        invalid++;
                        assertTrue(model.getInvalidGeneratorDescription().contains("< 0"));
                    }
                }
            }
        }
        assertTrue("valid " + valid + " with negative rates " + validWithNegative + " invalid " + invalid,
                validWithNegative > 100 && invalid > 100);
    }

    private static dr.evolution.tree.NodeRef tip(TreeModel tree, String taxon) {
        for (int i = 0; i < tree.getExternalNodeCount(); i++)
            if (tree.getTaxonId(i).equals(taxon))
                return tree.getExternalNode(i);
        throw new IllegalArgumentException(taxon);
    }

    private static void swapTips(TreeModel tree, String a, String b) {
        dr.evolution.tree.NodeRef na = tip(tree, a), nb = tip(tree, b);
        dr.evolution.tree.NodeRef pa = tree.getParent(na), pb = tree.getParent(nb);
        tree.beginTreeEdit();
        tree.removeChild(pa, na);
        tree.removeChild(pb, nb);
        tree.addChild(pa, nb);
        tree.addChild(pb, na);
        tree.endTreeEdit();
    }

    private static double maxModelDiff(HierarchicalSubstitutionModel a, HierarchicalSubstitutionModel b) {
        double d = 0.0;
        double[] x = new double[S * S], y = new double[S * S];
        a.getInfinitesimalMatrix(x);
        b.getInfinitesimalMatrix(y);
        for (int i = 0; i < x.length; i++)
            d = Math.max(d, Math.abs(x[i] - y[i]));
        for (double t : new double[]{0.05, 0.8}) {
            a.getTransitionProbabilities(t, x);
            b.getTransitionProbabilities(t, y);
            for (int i = 0; i < x.length; i++)
                d = Math.max(d, Math.abs(x[i] - y[i]));
        }
        double[] la = a.getBeagleModelLambdas(), lb = b.getBeagleModelLambdas();
        double[] ta = a.getBeagleModelTriples(), tb = b.getBeagleModelTriples();
        for (int i = 0; i < la.length; i++)
            d = Math.max(d, Math.abs(la[i] - lb[i]));
        for (int i = 0; i < 3 * (S - 1); i++)
            d = Math.max(d, Math.abs(ta[i] - tb[i]));
        return d;
    }

    public void testDefaultFollowsTopologyChanges() throws Exception {
        double[] pi = {0.1, 0.2, 0.3, 0.4};
        TreeModel tree = new DefaultTreeModel("characterTree", new NewickImporter("((A:1,G:1):1,(C:1,T:1):1);").importTree(null));
        Parameter frequencies = new Parameter.Default(pi);
        FrequencyModel f = new FrequencyModel(Nucleotides.INSTANCE, frequencies);
        double[] values = {0.7, 1.3, 0.9};
        for (boolean normalised : new boolean[]{false, true}) {
            Parameter rates = new Parameter.Default(values.clone());
            HierarchicalSubstitutionModel model = new HierarchicalSubstitutionModel("hierarchical",
                    new HierarchicalSubstitutionModel.HierarchicalRateProvider.Default(rates, tree, f, normalised));
            double[] before = new double[S * S];
            model.getTransitionProbabilities(0.3, before);
            double[] lowerBefore = {rates.getBounds().getLowerLimit(0), rates.getBounds().getLowerLimit(1),
                    rates.getBounds().getLowerLimit(2)};

            model.storeModelState();
            swapTips(tree, "G", "C");
            HierarchicalSubstitutionModel fresh = new HierarchicalSubstitutionModel("fresh",
                    new HierarchicalSubstitutionModel.HierarchicalRateProvider.Default(new Parameter.Default(values.clone()),
                            tree, f, normalised));
            assertEquals("rebuilt after the topology change", 0.0, maxModelDiff(model, fresh), 1e-15);
            assertTrue("the topology change matters", Math.abs(rates.getParameterValue(0) - 0.7) == 0.0
                    && maxModelDiff(model, fresh) == 0.0);
            double[] after = new double[S * S];
            model.getTransitionProbabilities(0.3, after);
            assertTrue("P changed with the topology", maxAbsDiff(before, after) > 1e-3);

            model.restoreModelState();
            double[] restored = new double[S * S];
            model.getTransitionProbabilities(0.3, restored);
            assertTrue("restored", java.util.Arrays.equals(before, restored));
            for (int i = 0; i < 3; i++)
                assertEquals("bounds restored", lowerBefore[i], rates.getBounds().getLowerLimit(i), 0.0);
        }
    }

    public void testParametricProvidersRefuseTopologyChanges() throws Exception {
        double[] pi = {0.1, 0.2, 0.3, 0.4};
        TreeModel tree = new DefaultTreeModel("characterTree", new NewickImporter("((A:1,G:1):1,(C:1,T:1):1);").importTree(null));
        FrequencyModel f = new FrequencyModel(Nucleotides.INSTANCE, new Parameter.Default(pi));
        Parameter kappa = new Parameter.Default(2.5);
        dr.evomodel.substmodel.nucleotide.HKY hky = new dr.evomodel.substmodel.nucleotide.HKY(kappa, f);
        HierarchicalSubstitutionModel model = new HierarchicalSubstitutionModel("hierarchical",
                dr.evomodel.substmodel.RelativeRatesProvider.hky(kappa, f, tree));
        double[] before = new double[S * S], expected = new double[S * S];
        model.getTransitionProbabilities(0.3, before);
        tree.setNodeHeight(tree.getRoot(), 3.0);
        double[] after = new double[S * S];
        model.getTransitionProbabilities(0.3, after);
        hky.getTransitionProbabilities(0.3, expected);
        assertTrue("a height change is harmless", java.util.Arrays.equals(before, after));
        assertEquals(0.0, maxAbsDiff(expected, after), 1e-13);
        try {
            swapTips(tree, "G", "C");
            fail("the HKY provider must refuse a topology change");
        } catch (IllegalStateException e) {
            assertTrue(e.getMessage(), e.getMessage().contains("cannot change") && e.getMessage().contains("ratesParameter"));
        }
    }

    public void testHeightChangeIsIgnored() throws Exception {
        TreeModel tree = new DefaultTreeModel("characterTree", new NewickImporter("((A:1,G:1):1,(C:1,T:1):1);").importTree(null));
        FrequencyModel f = new FrequencyModel(Nucleotides.INSTANCE, new Parameter.Default(new double[]{0.1, 0.2, 0.3, 0.4}));
        HierarchicalSubstitutionModel model = new HierarchicalSubstitutionModel("hierarchical",
                new HierarchicalSubstitutionModel.HierarchicalRateProvider.Default(new Parameter.Default(new double[]{0.7, 1.3, 0.9}),
                        tree, f, false));
        final int[] fired = {0};
        model.addModelListener(new dr.inference.model.ModelListener() {
            public void modelChangedEvent(dr.inference.model.Model m, Object object, int index) {
                fired[0]++;
            }

            public void modelRestored(dr.inference.model.Model m) {
            }
        });
        EigenDecomposition eigen = model.getEigenDecomposition();
        double[] before = new double[S * S];
        model.getTransitionProbabilities(0.3, before);

        tree.setNodeHeight(tree.getRoot(), 3.0);
        tree.setNodeHeight(tree.getInternalNode(0).equals(tree.getRoot()) ? tree.getInternalNode(1) : tree.getInternalNode(0), 0.5);
        assertEquals("a height change fires nothing", 0, fired[0]);
        assertSame("eigen decomposition still cached", eigen, model.getEigenDecomposition());
        double[] after = new double[S * S];
        model.getTransitionProbabilities(0.3, after);
        assertTrue(java.util.Arrays.equals(before, after));

        swapTips(tree, "G", "C");
        assertTrue("a topology change fires", fired[0] > 0);
    }

    /**
     * Stops the thread that sets it at one of its reads of the frequencies or the character tree, and lets a second
     * thread run there until it ends or waits for a lock.
     */
    private static class Stop {

        private Thread first;
        private Thread second;
        private int readsBefore;

        void set(int readsBefore, Thread second) {
            this.first = Thread.currentThread();
            this.second = second;
            this.readsBefore = readsBefore;
        }

        void read() {
            if (Thread.currentThread() == first && readsBefore-- == 0) {
                second.start();
                while (second.getState() == Thread.State.RUNNABLE) {
                    Thread.yield();
                }
            }
        }
    }

    private static HierarchicalSubstitutionModel buildWithStop(Parameter rates, Stop stop) throws Exception {
        Parameter pi = new Parameter.Default(new double[]{0.1, 0.2, 0.3, 0.4});
        FrequencyModel f = new FrequencyModel(Nucleotides.INSTANCE, pi) {
            @Override
            public double getFrequency(int i) {
                stop.read();
                return super.getFrequency(i);
            }
        };
        Tree imported = new NewickImporter("((A:1,G:1):1,(C:1,T:1):1);").importTree(null);
        TreeModel tree = new DefaultTreeModel("characterTree", imported) {
            @Override
            public NodeRef getNode(int i) {
                stop.read();
                return super.getNode(i);
            }
        };
        return new HierarchicalSubstitutionModel("hierarchical",
                new HierarchicalSubstitutionModel.HierarchicalRateProvider.Default(rates, tree, f, true));
    }

    private static double[] join(double[]... arrays) {
        return Arrays.stream(arrays).flatMapToDouble(Arrays::stream).toArray();
    }

    private static double[] fill(int length, Consumer<double[]> call) {
        double[] out = new double[length];
        call.accept(out);
        return out;
    }

    /**
     * Likelihoods that share one model ask it for its arrays on several threads. After a change of a rate a first
     * thread is stopped at each of its reads in turn, and a second thread makes its call there. Both must get what a
     * model with the same rates gives to one thread.
     */
    public void testCallsFromTwoThreads() throws Exception {
        final Map<String, Function<HierarchicalSubstitutionModel, double[]>> calls = new LinkedHashMap<>();
        calls.put("isValidGenerator", m -> new double[]{m.isValidGenerator() ? 1.0 : 0.0});
        calls.put("BEAGLE model", m -> join(m.getBeagleModelTriples(), m.getBeagleModelLambdas()));
        calls.put("eigen decomposition", m -> {
            EigenDecomposition ed = m.getEigenDecomposition();
            return join(ed.getEigenVectors(), ed.getInverseEigenVectors(), ed.getEigenValues());
        });
        calls.put("generator", m -> fill(S * S, m::getInfinitesimalMatrix));
        calls.put("P(0.1)", m -> fill(S * S, p -> m.getTransitionProbabilities(0.1, p)));
        calls.put("P(0.9)", m -> fill(S * S, p -> m.getTransitionProbabilities(0.9, p)));
        calls.put("bundle", m -> fill(m.getBundleLength(1), b -> m.fillBundle(0.4, new double[]{1.0}, b)));
        calls.put("clade rates", m -> new double[]{m.getCladeRate(S), m.getCladeRate(S + 1), m.getCladeRate(S + 2)});

        final Parameter rates = new Parameter.Default(new double[]{1.0, 1.0, 1.0});
        final Stop stop = new Stop();
        final HierarchicalSubstitutionModel model = buildWithStop(rates, stop);
        final HierarchicalSubstitutionModel expected = buildWithStop(rates, new Stop());
        for (String first : calls.keySet()) {
            for (String second : calls.keySet()) {
                int read = 0;
                while (true) {
                    rates.setParameterValue(read % (S - 1), 2.0 + read);
                    FutureTask<double[]> task = new FutureTask<>(() -> calls.get(second).apply(model));
                    Thread thread = new Thread(task);
                    stop.set(read, thread);
                    double[] fromFirst = calls.get(first).apply(model);
                    if (thread.getState() == Thread.State.NEW) {
                        break;
                    }
                    String when = ": " + first + " was stopped at read " + read + " for " + second;
                    assertTrue("wrong " + second + when, Arrays.equals(calls.get(second).apply(expected), task.get()));
                    assertTrue("wrong " + first + when, Arrays.equals(calls.get(first).apply(expected), fromFirst));
                    read++;
                }
                assertTrue(first + " reads nothing", read > 0);
            }
        }
    }
}
