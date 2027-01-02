/*
 * EpisodicBirthDeathSamplingModelTest.java
 *
 * Copyright © 2002-2024 the BEAST Development Team
 * http://beast.community/about
 *
 * This file is part of BEAST.
 *
 * BEAST is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as
 * published by the Free Software Foundation, either version 2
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

package test.dr.evomodel.speciation;

import dr.evolution.io.NewickImporter;
import dr.evolution.tree.FlexibleTree;
import dr.evolution.util.Units;
import dr.evomodel.birthdeath.EfficientBirthDeathLikelihood;
import dr.evomodel.birthdeath.EpisodicBirthDeathSamplingModel;
import dr.evomodel.tree.DefaultTreeModel;
import dr.inference.model.Parameter;
import junit.framework.TestCase;

/**
 * A change time at which no rate changes must not change the likelihood, conditioned or not,
 * wherever it lies: below the root, or between the root and the origin (issue #1332).
 */
public class EpisodicBirthDeathSamplingModelTest extends TestCase {

    // Root at 1.5, tip B sampled at 0.6
    private static final String NEWICK = "((A:1.0,B:0.4):0.5,C:1.5);";
    private static final double ORIGIN = 2.5;

    private static double logL(double[] grid, boolean condition) throws Exception {
        int n = grid.length;
        double[] birth = new double[n], death = new double[n], sampling = new double[n],
                treatment = new double[n], rho = new double[n];
        for (int i = 0; i < n; ++i) {
            birth[i] = 1.3;
            death[i] = 0.4;
            sampling[i] = 0.5;
        }
        rho[0] = 0.7;

        EpisodicBirthDeathSamplingModel model = new EpisodicBirthDeathSamplingModel(
                new Parameter.Default(birth), new Parameter.Default(death), new Parameter.Default(sampling),
                new Parameter.Default(treatment), new Parameter.Default(rho), new Parameter.Default(ORIGIN),
                condition, n, Double.POSITIVE_INFINITY, Units.Type.YEARS);
        model.setupTimeline(grid);

        FlexibleTree tree = (FlexibleTree) new NewickImporter(NEWICK).importTree(null);
        return new EfficientBirthDeathLikelihood(new DefaultTreeModel(tree), model, null, "test").getLogLikelihood();
    }

    private static void checkChangeTimes(boolean condition) throws Exception {
        double oneEpoch = logL(new double[]{0.0}, condition);
        assertEquals("change below the root", oneEpoch, logL(new double[]{0.0, 0.8}, condition), 1E-10);
        assertEquals("change between root and origin", oneEpoch, logL(new double[]{0.0, 2.0}, condition), 1E-10);
        assertEquals("changes on both sides of the root", oneEpoch, logL(new double[]{0.0, 0.8, 2.0}, condition), 1E-10);
    }

    public void testConditioned() throws Exception {
        checkChangeTimes(true);
    }

    public void testUnconditioned() throws Exception {
        checkChangeTimes(false);
    }
}
