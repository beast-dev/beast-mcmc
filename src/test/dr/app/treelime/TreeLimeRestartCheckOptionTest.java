/*
 * TreeLimeRestartCheckOptionTest.java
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

package test.dr.app.treelime;

import dr.app.beast.BeastParser;
import dr.app.beast.BeastVersion;
import dr.app.treelime.generator.BeastGenerator;
import dr.app.treelime.options.MaximizationOptions;
import dr.app.treelime.options.PartitionTreeModel;
import dr.app.treelime.options.TreeLimeOptions;
import dr.app.treelime.types.StartingTreeType;
import dr.evomodel.treedatalikelihood.discrete.MaximizerWrtParameter;
import dr.evomodelxml.tree.TimeTreeExportParser;
import dr.xml.XMLObject;
import junit.framework.TestCase;

import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.io.ObjectInputStream;
import java.io.ObjectOutputStream;
import java.io.StringReader;
import java.lang.reflect.Field;
import java.util.Map;

/**
 * The restartCheck setting of MaximizationOptions (its default, its bounds, files saved before it existed) and the
 * restart maximizers BeastGenerator writes from it.
 */
public class TreeLimeRestartCheckOptionTest extends TestCase {

    public void testDefault() {
        assertEquals(MaximizationOptions.DEFAULT_RESTART_CHECK, new MaximizationOptions().getRestartCheck());
        assertEquals(2, MaximizationOptions.DEFAULT_RESTART_CHECK);
    }

    public void testSetAndNone() {
        MaximizationOptions options = new MaximizationOptions();
        options.setRestartCheck(5);
        assertEquals(5, options.getRestartCheck());
        options.setRestartCheck(0);
        assertEquals(0, options.getRestartCheck());
    }

    public void testNegativeIsRefused() {
        try {
            new MaximizationOptions().setRestartCheck(-1);
            fail("a negative restart count was accepted");
        } catch (IllegalArgumentException expected) {
            // refused
        }
    }

    public void testSurvivesSerialization() throws Exception {
        MaximizationOptions options = new MaximizationOptions();
        options.setRestartCheck(3);
        assertEquals(3, roundTrip(options).getRestartCheck());
    }

    // a file saved before the setting existed deserializes with the field null: the default applies
    public void testOlderFileGetsTheDefault() throws Exception {
        MaximizationOptions options = new MaximizationOptions();
        Field field = MaximizationOptions.class.getDeclaredField("restartCheck");
        field.setAccessible(true);
        field.set(options, null);
        assertEquals(MaximizationOptions.DEFAULT_RESTART_CHECK, roundTrip(options).getRestartCheck());
    }

    // the generator: restartCheck complete restarts after the export, with past = 1, and one report of them
    public void testGeneratorWritesTheRestarts() throws Exception {
        TreeLimeOptions options = primates();
        if (options == null) {
            return;
        }
        String xml = TreeLimeHarness.generate(options);
        int exportAt = xml.indexOf("<" + TimeTreeExportParser.TIME_TREE_EXPORT);
        assertTrue("the results are exported", exportAt > 0);
        for (int k = 1; k <= MaximizationOptions.DEFAULT_RESTART_CHECK; k++) {
            String tag = "<maximizeWrtParameter id=\"" + BeastGenerator.RESTART_CHECK + k + "\"";
            int at = xml.indexOf(tag);
            assertTrue("restart " + k + " is written", at > 0);
            assertTrue("restart " + k + " follows the export", at > exportAt);
            String element = xml.substring(at, xml.indexOf("</maximizeWrtParameter>", at));
            assertTrue(element.contains("past=\"1\""));
            assertTrue(element.contains("nIterations=\"" + options.maximizationOptions.nIterations + "\""));
            assertTrue(element.contains("<compoundGradient idref=\"" + BeastGenerator.MAXIMIZER_GRADIENT + "\"/>"));
            assertTrue(xml.contains("<maximizeWrtParameter idref=\"" + BeastGenerator.RESTART_CHECK + k + "\"/>"));
        }
        assertFalse(xml.contains("id=\"" + BeastGenerator.RESTART_CHECK + (MaximizationOptions.DEFAULT_RESTART_CHECK + 1) + "\""));
        assertTrue(xml.contains(BeastGenerator.RESTART_CHECK_SUFFIX + "\""));
        // the maximizer itself keeps past = 10
        String maximizer = xml.substring(xml.indexOf("<maximizeWrtParameter id=\"" + BeastGenerator.MAXIMIZER + "\""));
        assertTrue(maximizer.substring(0, maximizer.indexOf(">")).contains("past=\"10\""));
        TreeLimeHarness.assertIdsResolve(xml);

        options.maximizationOptions.setRestartCheck(0);
        String none = TreeLimeHarness.generate(options);
        assertFalse(none.contains(BeastGenerator.RESTART_CHECK + "1"));
        assertFalse(none.contains(BeastGenerator.RESTART_CHECK_SUFFIX));
    }

    // the restarts run from the maximizer's endpoint and never lower the density
    public void testRestartsContinueFromTheEndpoint() throws Exception {
        TreeLimeOptions options = primates();
        if (options == null) {
            return;
        }
        options.maximizationOptions.nIterations = 5000;
        String xml = TreeLimeHarness.generate(options);
        // run them here rather than while parsing; the reports and the export would write files
        xml = xml.replace("<maximizeWrtParameter id=\"", "<maximizeWrtParameter maximizeOnParse=\"false\" id=\"");
        int cut = xml.indexOf("<!-- The optimum");
        int restarts = xml.indexOf("<maximizeWrtParameter maximizeOnParse=\"false\" id=\"" + BeastGenerator.RESTART_CHECK + "1\"");
        String body = xml.substring(0, cut) + xml.substring(restarts, xml.lastIndexOf("<report"));
        body = body.substring(0, body.lastIndexOf("</maximizeWrtParameter>") + "</maximizeWrtParameter>".length());
        Map<String, XMLObject> objects = new BeastParser(new String[]{}, null, false, false, false,
                new BeastVersion()).parse(new StringReader(body + "\n</beast>\n"), false);
        MaximizerWrtParameter maximizer =
                (MaximizerWrtParameter) objects.get(BeastGenerator.MAXIMIZER).getNativeObject();
        maximizer.maximize();
        double previous = maximizer.getLikelihood().getLogLikelihood();
        for (int k = 1; k <= MaximizationOptions.DEFAULT_RESTART_CHECK; k++) {
            MaximizerWrtParameter restart =
                    (MaximizerWrtParameter) objects.get(BeastGenerator.RESTART_CHECK + k).getNativeObject();
            assertSame(maximizer.getLikelihood(), restart.getLikelihood());
            restart.maximize();
            double now = restart.getLikelihood().getLogLikelihood();
            assertTrue("restart " + k + " lowered the density: " + previous + " -> " + now, now >= previous - 1E-9);
            assertTrue("restart " + k + " ran " + restart.getIterations() + " iterations", restart.getIterations() >= 0);
            previous = now;
        }
    }

    private static TreeLimeOptions primates() throws Exception {
        TreeLimeOptions options = TreeLimeHarness.importData(TreeLimeHarness.TWO_PARTITIONS);
        if (options == null) {
            return null;
        }
        for (PartitionTreeModel tree : options.getPartitionTreeModels()) {
            tree.setStartingTreeType(StartingTreeType.UPGMA);
        }
        options.maximizationOptions.nIterations = 200;
        options.maximizationOptions.printToScreen = false;
        return options;
    }

    private static MaximizationOptions roundTrip(MaximizationOptions options) throws Exception {
        ByteArrayOutputStream bytes = new ByteArrayOutputStream();
        try (ObjectOutputStream out = new ObjectOutputStream(bytes)) {
            out.writeObject(options);
        }
        try (ObjectInputStream in = new ObjectInputStream(new ByteArrayInputStream(bytes.toByteArray()))) {
            return (MaximizationOptions) in.readObject();
        }
    }
}
