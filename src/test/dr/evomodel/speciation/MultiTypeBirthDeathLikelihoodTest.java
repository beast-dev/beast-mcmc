/*
 * MultiTypeBirthDeathLikelihoodTest.java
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

package test.dr.evomodel.speciation;

import dr.evolution.io.NewickImporter;
import dr.evolution.tree.FlexibleTree;
import dr.evolution.tree.NodeRef;
import dr.evolution.util.Units;
import dr.evomodel.birthdeath.EfficientBirthDeathLikelihood;
import dr.evomodel.speciation.MultiTypeBirthDeathLogger;
import dr.evomodel.speciation.MultiTypeBirthDeathSerialSamplingModel;
import dr.evomodel.birthdeath.EpisodicBirthDeathSamplingModel;
import dr.evomodel.speciation.SpeciationLikelihood;
import dr.evomodel.tree.DefaultTreeModel;
import dr.inference.loggers.LogColumn;
import dr.inference.loggers.NumberColumn;
import dr.inference.model.Likelihood;
import dr.inference.model.Parameter;
import dr.math.MathUtils;
import junit.framework.Test;
import junit.framework.TestCase;
import junit.framework.TestSuite;

import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/**
 * @author Marc A. Suchard
 * @author Claude
 * @author Yucai Shao
 */
public class MultiTypeBirthDeathLikelihoodTest extends TestCase {

    private static final String NEWICK = "((1:1.0,2:1.0):1.0,3:2.0);";
    private static final double LAMBDA = 1.5;
    private static final double MU = 0.4;
    private static final double PSI = 0.3;
    private static final double R = 1.0;
    private static final double RHO = 0.2;
    private static final double ORIGIN = 4.0;
    private static final double KAPPA = 2.0 * Math.log(2.0) - Math.log(6.0);

    public MultiTypeBirthDeathLikelihoodTest(String name) {
        super(name);
    }

    private DefaultTreeModel makeTree(String[] tipTaxonIds, String[] tipTypes) throws Exception {
        NewickImporter importer = new NewickImporter(NEWICK);
        FlexibleTree flexTree = (FlexibleTree) importer.importTree(null);
        for (int i = 0; i < flexTree.getExternalNodeCount(); ++i) {
            NodeRef node = flexTree.getExternalNode(i);
            String id = flexTree.getNodeTaxon(node).getId();
            for (int k = 0; k < tipTaxonIds.length; ++k) {
                if (tipTaxonIds[k].equals(id)) {
                    flexTree.getNodeTaxon(node).setAttribute("state", tipTypes[k]);
                }
            }
        }
        return new DefaultTreeModel(flexTree);
    }

    private double referenceLogL(DefaultTreeModel tree, boolean condition) {
        EpisodicBirthDeathSamplingModel refModel = new EpisodicBirthDeathSamplingModel(
                new Parameter.Default(LAMBDA), new Parameter.Default(MU), new Parameter.Default(PSI),
                new Parameter.Default(R), new Parameter.Default(RHO), new Parameter.Default(ORIGIN),
                condition, 1, Double.POSITIVE_INFINITY, Units.Type.YEARS);
        refModel.setupTimeline(null);
        // The reference model's likelihood lives behind the interval-processing (Efficient)
        // machinery; a plain SpeciationLikelihood cannot drive it (calculateTreeLogLikelihood
        // is intentionally unimplemented on NewBirthDeathSerialSamplingModel itself).
        EfficientBirthDeathLikelihood refLikelihood = new EfficientBirthDeathLikelihood(tree, refModel, null, "ref");
        return refLikelihood.getLogLikelihood();
    }

    private static MultiTypeBirthDeathSerialSamplingModel unreachableSecondType(String name, double[] rootFrequencies,
                                                                              boolean condition) {
        return new MultiTypeBirthDeathSerialSamplingModel(name, new String[]{"A", "B"}, "state",
                new Parameter.Default(new double[]{LAMBDA, 0.0}),
                new Parameter.Default(new double[]{MU, MU}),
                new Parameter.Default(new double[]{PSI, PSI}),
                null, null,
                new Parameter.Default(new double[]{R, R}),
                new Parameter.Default(new double[]{RHO, RHO}),
                rootFrequencies == null ? null : new Parameter.Default(rootFrequencies), null, null, 0.0,
                new Parameter.Default(ORIGIN), condition,
                new double[]{0.0}, 0.0, 0.0, 0, 0, Units.Type.YEARS);
    }

    public void testUnreachableSecondTypeDilutesConditioning() throws Exception {

        DefaultTreeModel tree = makeTree(new String[]{"1", "2", "3"}, new String[]{"A", "A", "A"});
        double refUnconditioned = referenceLogL(tree, false);
        double refConditioned = referenceLogL(tree, true);

        double mt = new SpeciationLikelihood(tree,
                unreachableSecondType("mtbdA", new double[]{1.0, 0.0}, false), "mtA").getLogLikelihood();
        System.out.println("Unconditioned, root in A: reference = " + refUnconditioned + ", multi-type - kappa = "
                + (mt - KAPPA));
        assertEquals(refUnconditioned, mt - KAPPA, 1e-5);

        mt = new SpeciationLikelihood(tree,
                unreachableSecondType("mtbdB", new double[]{1.0, 0.0}, true), "mtB").getLogLikelihood();
        System.out.println("Conditioned, root in A:   reference = " + refConditioned + ", multi-type - kappa = "
                + (mt - KAPPA));
        assertEquals(refConditioned, mt - KAPPA, 1e-5);

        mt = new SpeciationLikelihood(tree, unreachableSecondType("mtbdC", null, false), "mtC").getLogLikelihood();
        System.out.println("Unconditioned, uniform:   reference - log 2 = " + (refUnconditioned - Math.log(2.0))
                + ", multi-type - kappa = " + (mt - KAPPA));
        assertEquals(refUnconditioned - Math.log(2.0), mt - KAPPA, 1e-5);

        mt = new SpeciationLikelihood(tree, unreachableSecondType("mtbdD", null, true), "mtD").getLogLikelihood();
        double survivalA = Math.exp(refUnconditioned - refConditioned);
        double eB = MU / (MU + PSI) + (1.0 - RHO - MU / (MU + PSI)) * Math.exp(-(MU + PSI) * ORIGIN);
        double diluted = refUnconditioned - Math.log(2.0) - Math.log(0.5 * (survivalA + 1.0 - eB));
        System.out.println("Conditioned, uniform:     reference diluted by B = " + diluted + ", multi-type - kappa = "
                + (mt - KAPPA));
        assertEquals("uniform root, conditioned: the density over 1 - (E_A + E_B) / 2, with B's survival in the "
                + "conditioning", diluted, mt - KAPPA, 1e-5);
    }

    public void testTwoTypeSanity() throws Exception {

        DefaultTreeModel tree = makeTree(new String[]{"1", "2", "3"}, new String[]{"A", "B", "A"});

        String[] typeLabels = {"A", "B"};
        Parameter birthRate = new Parameter.Default(new double[]{1.2, 1.0});
        Parameter birthRateAmongTypes = new Parameter.Default(new double[]{0.1, 0.1});
        Parameter migrationRate = new Parameter.Default(new double[]{0.3, 0.3});
        Parameter deathRate = new Parameter.Default(new double[]{0.3, 0.3});
        Parameter samplingRate = new Parameter.Default(new double[]{0.2, 0.2});
        Parameter treatment = new Parameter.Default(new double[]{1.0, 1.0});
        Parameter samplingProb = new Parameter.Default(new double[]{0.2, 0.2});
        Parameter originParam = new Parameter.Default(4.0);

        MultiTypeBirthDeathSerialSamplingModel mtModel = new MultiTypeBirthDeathSerialSamplingModel(
                "mtbd2", typeLabels, "state", birthRate, deathRate, samplingRate, birthRateAmongTypes, migrationRate,
                treatment, samplingProb, null, null, null, 0.0, originParam, true,
                new double[]{0.0}, 0.0, 0.0, 0, 0, Units.Type.YEARS);

        Likelihood mtLikelihood = new SpeciationLikelihood(tree, mtModel, "mt2");
        double logL = mtLikelihood.getLogLikelihood();

        System.out.println("Two-type sanity check logL = " + logL);

        assertTrue("log-likelihood should be finite", !Double.isInfinite(logL) && !Double.isNaN(logL));
    }

    private static Map<String, NumberColumn> columnsByName(MultiTypeBirthDeathLogger logger) {
        Map<String, NumberColumn> map = new LinkedHashMap<String, NumberColumn>();
        for (LogColumn column : logger.getColumns()) {
            String label = column.getLabel();
            map.put(label.substring(label.indexOf('.') + 1), (NumberColumn) column);
        }
        return map;
    }

    private static final String[][] COUNT_PAIRS = {
            {"migrations.A.to.B", "migrations.A.to.B.sampled"},
            {"migrations.B.to.A", "migrations.B.to.A.sampled"},
            {"cladogeneticBirths.A.to.B", "transmissions.A.to.B.atNodes"},
            {"cladogeneticBirths.B.to.A", "transmissions.B.to.A.atNodes"},
    };

    /**
     * Averages sampled type histories over many draws at fixed rates and checks each against the analytic expected
     * event count, which is computed by a separate code path.  Returns the sampled means.
     */
    private double[] sampledHistoryMeans(String[] tipTypes, int replicates) throws Exception {

        DefaultTreeModel tree = makeTree(new String[]{"1", "2", "3"}, tipTypes);

        Parameter birthRate = new Parameter.Default(new double[]{1.2, 1.0});
        Parameter birthRateAmongTypes = new Parameter.Default(new double[]{0.1, 0.1});
        Parameter migrationRate = new Parameter.Default(new double[]{0.3, 0.3});
        Parameter deathRate = new Parameter.Default(new double[]{0.3, 0.3});
        Parameter samplingRate = new Parameter.Default(new double[]{0.2, 0.2});
        Parameter treatment = new Parameter.Default(new double[]{1.0, 1.0});
        Parameter samplingProb = new Parameter.Default(new double[]{0.2, 0.2});
        Parameter originParam = new Parameter.Default(4.0);

        MultiTypeBirthDeathSerialSamplingModel mtModel = new MultiTypeBirthDeathSerialSamplingModel(
                "mtbdHistory", new String[]{"A", "B"}, "state", birthRate, deathRate, samplingRate,
                birthRateAmongTypes, migrationRate, treatment, samplingProb, null, null, null, 0.0, originParam, true,
                new double[]{0.0}, 0.0, 0.0, 0, 0, Units.Type.YEARS);

        List<Likelihood> likelihoods = Collections.<Likelihood>singletonList(
                new SpeciationLikelihood(tree, mtModel, "mtHistory"));

        Map<String, NumberColumn> sampled =
                columnsByName(new MultiTypeBirthDeathLogger("history", likelihoods, true));
        Map<String, NumberColumn> analytic =
                columnsByName(new MultiTypeBirthDeathLogger("counts", likelihoods, false));

        double[][] draws = new double[COUNT_PAIRS.length][replicates];
        for (int rep = 0; rep < replicates; ++rep) {
            // Touching a parameter invalidates the cached history, so each replicate is an independent draw at
            // unchanged rates.
            birthRate.setParameterValue(0, birthRate.getParameterValue(0));
            for (int k = 0; k < COUNT_PAIRS.length; ++k) {
                draws[k][rep] = sampled.get(COUNT_PAIRS[k][0]).getDoubleValue();
            }
        }

        double[] means = new double[COUNT_PAIRS.length];
        for (int k = 0; k < COUNT_PAIRS.length; ++k) {
            double expected = analytic.get(COUNT_PAIRS[k][1]).getDoubleValue();

            double mean = 0.0;
            for (double value : draws[k]) mean += value;
            mean /= replicates;
            means[k] = mean;

            double variance = 0.0;
            for (double value : draws[k]) variance += (value - mean) * (value - mean);
            variance /= (replicates - 1);
            double standardError = Math.sqrt(variance / replicates);

            System.out.println("  " + COUNT_PAIRS[k][0] + ": sampled mean = " + mean + " +/- " + standardError
                    + ", expected = " + expected);

            if (expected > 0.0) {
                assertTrue(COUNT_PAIRS[k][0] + " should vary across draws", variance > 0.0);
            }
            assertEquals(COUNT_PAIRS[k][0] + " should converge to " + COUNT_PAIRS[k][1],
                    expected, mean, 4.0 * standardError + 1e-9);
        }
        return means;
    }

    /**
     * The sampled type histories and the analytic expected event counts are two independent readings of the same
     * posterior, so averaging the former over many draws at fixed rates must converge to the latter.
     * <p/>
     * Agreement alone would not rule out both code paths ignoring the data, so the two tip configurations also have
     * to disagree with each other: the same rates on tips A, B, A and on tips A, A, A must give materially different
     * counts.  A sampler drawing from the process prior would return the same answer for both.
     */
    public void testSampledHistoryMatchesExpectedCounts() throws Exception {

        final int replicates = 20000;
        MathUtils.setSeed(42);

        System.out.println("Tips A, B, A:");
        double[] mixed = sampledHistoryMeans(new String[]{"A", "B", "A"}, replicates);

        System.out.println("Tips A, A, A:");
        double[] uniform = sampledHistoryMeans(new String[]{"A", "A", "A"}, replicates);

        for (int k = 0; k < 2; ++k) {
            System.out.println("  " + COUNT_PAIRS[k][0] + ": A,B,A = " + mixed[k] + " vs A,A,A = " + uniform[k]);
            // The Monte Carlo standard error above is around 0.007, so 0.05 is well clear of sampling noise.
            assertTrue(COUNT_PAIRS[k][0] + " must depend on the observed tip types",
                    Math.abs(mixed[k] - uniform[k]) > 0.05);
        }
    }

    public static Test suite() {
        return new TestSuite(MultiTypeBirthDeathLikelihoodTest.class);
    }
}
