/*
 * StaleScaleFactorLikelihoodTest.java
 *
 * Copyright © 2002-2024 the BEAST Development Team
 * http://beast.community/about
 *
 * This file is part of BEAST.
 *
 * BEAST is free software; you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as
 * published by the Free Software Foundation; either version 2
 * of the License, or (at your option) any later version.
 *
 * BEAST is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with BEAST; if not, write to the
 * Free Software Foundation, Inc., 51 Franklin St, Fifth Floor,
 * Boston, MA  02110-1301  USA
 *
 */

package test.dr.evomodel.treedatalikelihood;

import dr.evolution.alignment.SimpleAlignment;
import dr.evolution.alignment.SitePatterns;
import dr.evolution.datatype.Nucleotides;
import dr.evolution.sequence.Sequence;
import dr.evolution.tree.SimpleNode;
import dr.evolution.tree.SimpleTree;
import dr.evolution.util.Taxon;
import dr.evomodel.branchmodel.HomogeneousBranchModel;
import dr.evomodel.branchratemodel.StrictClockBranchRates;
import dr.evomodel.siteratemodel.GammaSiteRateModel;
import dr.evomodel.substmodel.FrequencyModel;
import dr.evomodel.substmodel.nucleotide.HKY;
import dr.evomodel.tree.DefaultTreeModel;
import dr.evomodel.treedatalikelihood.BeagleDataLikelihoodDelegate;
import dr.evomodel.treedatalikelihood.PreOrderSettings;
import dr.evomodel.treedatalikelihood.TreeDataLikelihood;
import dr.evomodel.treelikelihood.PartialsRescalingScheme;
import dr.inference.model.Parameter;
import junit.framework.TestCase;

/**
 * The dynamic rescaling scheme reuses the scale factors of an earlier evaluation. After a large change the partials
 * underflow with them, although the likelihood is finite. It must then be evaluated again with fresh scale factors,
 * whether or not rescaling is delayed until the first underflow.
 * <p>
 * The tree is a spine of mismatched cherries. The likelihood of each is about proportional to the clock rate, so that
 * of all of them, with the factors of a rate of one, underflows at a rate of 1E-6.
 */
public class StaleScaleFactorLikelihoodTest extends TestCase {

    private static final int CHERRIES = 80;
    private static final double SLOW = 1E-6;

    public StaleScaleFactorLikelihoodTest(String name) {
        super(name);
    }

    public void testDelayed() {
        check(true);
    }

    public void testNotDelayed() {
        check(false);
    }

    private void check(boolean delayUntilUnderflow) {

        Fixture always = new Fixture(PartialsRescalingScheme.ALWAYS, false);
        final double fastLogL = always.evaluate(1.0);
        final double slowLogL = always.evaluate(SLOW);
        assertTrue("reference " + slowLogL, Double.isFinite(slowLogL));

        Fixture dynamic = new Fixture(PartialsRescalingScheme.DYNAMIC, delayUntilUnderflow);
        for (int i = 0; i < 4; ++i) { // past the dynamic scheme's initial rescalings
            assertEquals(fastLogL, dynamic.evaluate(1.0), 1E-8 * Math.abs(fastLogL));
        }

        // a proposal that underflows with the old factors, rejected
        dynamic.likelihood.storeModelState();
        final long before = dynamic.partialsCount();
        assertEquals("proposed", slowLogL, dynamic.evaluate(SLOW), 1E-8 * Math.abs(slowLogL));
        assertEquals("evaluated twice", 2 * 2 * CHERRIES, dynamic.partialsCount() - before);
        dynamic.likelihood.restoreModelState();
        assertEquals("restored", fastLogL, dynamic.likelihood.getLogLikelihood(), 1E-8 * Math.abs(fastLogL));
        assertEquals("after the rejection", fastLogL, dynamic.evaluate(1.0), 1E-8 * Math.abs(fastLogL));

        // and one that is accepted
        assertEquals("accepted", slowLogL, dynamic.evaluate(SLOW), 1E-8 * Math.abs(slowLogL));
        assertEquals("evaluated again", slowLogL, dynamic.evaluate(SLOW), 1E-8 * Math.abs(slowLogL));
    }

    private static class Fixture {

        final TreeDataLikelihood likelihood;
        final Parameter rate = new Parameter.Default("rate", 1.0, 0.0, Double.POSITIVE_INFINITY);

        Fixture(PartialsRescalingScheme scheme, boolean delayUntilUnderflow) {

            SimpleAlignment alignment = new SimpleAlignment();
            alignment.setDataType(Nucleotides.INSTANCE);

            SimpleNode node = tip(alignment, "outgroup", "A");
            double height = 0.1;
            for (int i = 0; i < CHERRIES; ++i) {
                SimpleNode cherry = parent(tip(alignment, "cherry" + i + "a", "A"),
                        tip(alignment, "cherry" + i + "c", "C"), 0.1);
                height += 0.1;
                node = parent(node, cherry, height);
            }
            DefaultTreeModel tree = new DefaultTreeModel(new SimpleTree(node));

            HKY model = new HKY(2.0, new FrequencyModel(Nucleotides.INSTANCE, new double[]{0.3, 0.2, 0.2, 0.3}));

            BeagleDataLikelihoodDelegate delegate = new BeagleDataLikelihoodDelegate(tree,
                    new SitePatterns(alignment), new HomogeneousBranchModel(model),
                    new GammaSiteRateModel("siteModel", 0.5, 1), false, false, scheme, delayUntilUnderflow,
                    PreOrderSettings.getDefault());

            likelihood = new TreeDataLikelihood(delegate, tree, new StrictClockBranchRates(rate));
        }

        double evaluate(double clockRate) {
            rate.setParameterValue(0, clockRate);
            likelihood.makeDirty();
            return likelihood.getLogLikelihood();
        }

        long partialsCount() {
            return likelihood.getDataLikelihoodDelegate().getTotalCalculationCount();
        }

        private static SimpleNode tip(SimpleAlignment alignment, String name, String state) {
            Taxon taxon = new Taxon(name);
            alignment.addSequence(new Sequence(taxon, state));
            SimpleNode tip = new SimpleNode();
            tip.setTaxon(taxon);
            tip.setHeight(0.0);
            return tip;
        }

        private static SimpleNode parent(SimpleNode left, SimpleNode right, double height) {
            SimpleNode parent = new SimpleNode();
            parent.setHeight(height);
            parent.addChild(left);
            parent.addChild(right);
            return parent;
        }
    }
}
