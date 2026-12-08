package test.dr.evomodel.branchratemodel;

import dr.evolution.io.NewickImporter;
import dr.evolution.tree.NodeRef;
import dr.evomodel.branchratemodel.ArbitraryBranchRates;
import dr.evolution.tree.BranchRates;
import dr.evomodel.branchratemodel.BranchSpecificFixedEffects;
import dr.evomodel.branchratemodel.CountableBranchCategoryProvider;
import dr.evomodel.branchratemodel.ContinuousBranchValueProvider;
import dr.evomodel.branchratemodel.HeightDifferentiableBranchRates;
import dr.evomodel.branchratemodel.RateEpochBranchRateModel;
import dr.evomodel.tree.DefaultTreeModel;
import dr.evomodel.tree.TreeModel;
import dr.inference.model.Parameter;
import dr.util.Transform;
import junit.framework.TestCase;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;

/**
 * Checks the node-height derivatives of log branch rates against central differences, for a time-averaged
 * epoch rate and for a location-scale relaxed clock whose location is log-linear in that epoch rate.
 */
public class HeightDifferentiableBranchRatesTest extends TestCase {

    // node heights: (A,B) 1, (C,D) 1, ((A,B),(C,D)) 2, (E,F) 1, ((E,F),G) 3, ingroup 4, root 5
    private static final String NEWICK = "((((A:1,B:1):1,(C:1,D:1):1):2,((E:1,F:1):2,G:3):1):1,H:5);";

    // epoch boundaries placed away from every node height so central differences do not cross them
    private static final double[] TIMES = {0.7, 2.3, 3.6};
    private static final double[] RATES = {4.0, 1.5, 0.25, 0.05};

    private TreeModel tree;
    private RateEpochBranchRateModel epochRates;

    @Override
    protected void setUp() throws Exception {
        tree = new DefaultTreeModel("treeModel", new NewickImporter(NEWICK).importTree(null), false, false);
        Parameter[] times = new Parameter[TIMES.length];
        for (int i = 0; i < TIMES.length; i++) {
            times[i] = new Parameter.Default(TIMES[i]);
        }
        Parameter[] rates = new Parameter[RATES.length];
        for (int i = 0; i < RATES.length; i++) {
            rates[i] = new Parameter.Default(RATES[i]);
        }
        epochRates = new RateEpochBranchRateModel(times, rates);
    }

    public void testEpochRateDerivatives() {
        checkDerivatives(epochRates, epochRates);
    }

    public void testLocationScaleClockWithEpochLocation() {
        List<BranchRates> providers = new ArrayList<>();
        providers.add(epochRates);
        BranchSpecificFixedEffects.Default linear = new BranchSpecificFixedEffects.Default("fixedEffects",
                Collections.<CountableBranchCategoryProvider>emptyList(),
                Collections.<ContinuousBranchValueProvider>emptyList(),
                providers, new Parameter.Default(0.8), false);
        BranchSpecificFixedEffects location = new BranchSpecificFixedEffects.Transformed(linear, new Transform.LogTransform());

        Parameter raw = new Parameter.Default(tree.getNodeCount() - 1, 1.0);
        for (int i = 0; i < raw.getDimension(); i++) {
            raw.setParameterValue(i, 0.5 + 0.1 * i);
        }
        ArbitraryBranchRates clock = new ArbitraryBranchRates(tree, raw,
                ArbitraryBranchRates.make(false, false, false, location, new Parameter.Default(0.3)), false);

        checkDerivatives(clock, clock);
    }

    private void checkDerivatives(BranchRates rates, HeightDifferentiableBranchRates derivatives) {
        final double step = 1E-6;
        int checked = 0;
        for (int n = 0; n < tree.getNodeCount(); n++) {
            NodeRef node = tree.getNode(n);
            if (tree.isRoot(node)) {
                continue;
            }
            NodeRef parent = tree.getParent(node);

            double analytic = derivatives.getLogRateDerivativeWrtParentHeight(tree, node);
            double numeric = centralDifference(rates, node, parent, step);
            assertEquals("parent end of branch above node " + n, numeric, analytic, 1E-5 * Math.max(1.0, Math.abs(numeric)));

            if (!tree.isExternal(node)) {
                analytic = derivatives.getLogRateDerivativeWrtNodeHeight(tree, node);
                numeric = centralDifference(rates, node, node, step);
                assertEquals("node end of branch above node " + n, numeric, analytic, 1E-5 * Math.max(1.0, Math.abs(numeric)));
            }
            checked++;
        }
        assertEquals(tree.getNodeCount() - 1, checked);
    }

    // d log(rate of the branch above node) / d(height of moved)
    private double centralDifference(BranchRates rates, NodeRef node, NodeRef moved, double step) {
        final double h0 = tree.getNodeHeight(moved);
        tree.setNodeHeight(moved, h0 + step);
        final double up = Math.log(rates.getBranchRate(tree, node));
        tree.setNodeHeight(moved, h0 - step);
        final double down = Math.log(rates.getBranchRate(tree, node));
        tree.setNodeHeight(moved, h0);
        return (up - down) / (2.0 * step);
    }
}
