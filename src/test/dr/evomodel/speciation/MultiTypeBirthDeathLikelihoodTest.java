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
import dr.evomodel.speciation.MultiTypeBirthDeathSerialSamplingModel;
import dr.evomodel.birthdeath.EpisodicBirthDeathSamplingModel;
import dr.evomodel.speciation.SpeciationLikelihood;
import dr.evomodel.tree.DefaultTreeModel;
import dr.inference.model.Likelihood;
import dr.inference.model.Parameter;
import junit.framework.Test;
import junit.framework.TestCase;
import junit.framework.TestSuite;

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

    public static Test suite() {
        return new TestSuite(MultiTypeBirthDeathLikelihoodTest.class);
    }
}
