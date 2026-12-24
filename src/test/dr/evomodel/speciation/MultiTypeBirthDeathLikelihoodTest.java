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
import dr.evolution.tree.TreeTrait;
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

import java.util.ArrayList;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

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
            {"hiddenCrossBirths.A.to.B", "transmissions.A.to.B.hiddenSwitch"},
            {"hiddenCrossBirths.B.to.A", "transmissions.B.to.A.hiddenSwitch"},
            {"time.A", "time.A"},
            {"time.B", "time.B"},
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

    private static final class Event {
        final double height;
        final String from;
        final String to;

        Event(double height, String from, String to) {
            this.height = height;
            this.from = from;
            this.to = to;
        }
    }

    /** Reads back "{{h,from,to},{h,from,to}}" the way NexusImporter.parseValue would. */
    private static List<Event> parseHistory(String value) {
        List<Event> events = new ArrayList<Event>();
        if (value == null) return events;
        assertTrue("a history must be a brace-wrapped array of events, got " + value,
                value.startsWith("{{") && value.endsWith("}}"));
        String body = value.substring(1, value.length() - 1);
        for (String element : body.split("(?<=\\}),(?=\\{)")) {
            String[] field = element.substring(1, element.length() - 1).split(",");
            assertEquals("every event carries height, from and to: " + element, 3, field.length);
            events.add(new Event(Double.parseDouble(field[0]), field[1], field[2]));
        }
        return events;
    }

    private MultiTypeBirthDeathLogger historyLogger(String[] tipTypes, double finalSampleOffset,
                                                    double crossBirthRate, DefaultTreeModel[] out) throws Exception {
        return historyLogger(tipTypes, finalSampleOffset, crossBirthRate, out, MultiTypeBirthDeathLogger.Events.BOTH);
    }

    private MultiTypeBirthDeathLogger historyLogger(String[] tipTypes, double finalSampleOffset,
                                                    double crossBirthRate, DefaultTreeModel[] out,
                                                    MultiTypeBirthDeathLogger.Events events) throws Exception {
        DefaultTreeModel tree = makeTree(new String[]{"1", "2", "3"}, tipTypes);
        out[0] = tree;
        MultiTypeBirthDeathSerialSamplingModel mtModel = new MultiTypeBirthDeathSerialSamplingModel(
                "mtbdTrait", new String[]{"A", "B"}, "state",
                new Parameter.Default(new double[]{1.2, 1.0}), new Parameter.Default(new double[]{0.3, 0.3}),
                new Parameter.Default(new double[]{0.2, 0.2}),
                new Parameter.Default(new double[]{crossBirthRate, crossBirthRate}),
                new Parameter.Default(new double[]{0.3, 0.3}), new Parameter.Default(new double[]{1.0, 1.0}),
                new Parameter.Default(new double[]{0.2, 0.2}), null, null, null, 0.0,
                new Parameter.Default(4.0), true, new double[]{0.0}, finalSampleOffset, 0.0, 0, 0, Units.Type.YEARS);
        List<Likelihood> likelihoods = Collections.<Likelihood>singletonList(
                new SpeciationLikelihood(tree, mtModel, "mtTrait"));
        return new MultiTypeBirthDeathLogger("trait", likelihoods, true, events);
    }

    /**
     * The mtbd.history trait must describe the same realization as mtbd.type: a continuous path
     * from the parent's type down to the node's own type, with event heights running from the
     * parent end toward the node and lying strictly inside the branch.
     */
    private int checkHistoryTrait(String[] tipTypes, double finalSampleOffset, double crossBirthRate) throws Exception {
        DefaultTreeModel[] box = new DefaultTreeModel[1];
        MultiTypeBirthDeathLogger logger = historyLogger(tipTypes, finalSampleOffset, crossBirthRate, box);
        DefaultTreeModel tree = box[0];

        TreeTrait history = logger.getTreeTrait(MultiTypeBirthDeathLogger.HISTORY_TRAIT);
        TreeTrait nodeType = logger.getTreeTrait(MultiTypeBirthDeathLogger.NODE_TYPE_TRAIT);
        TreeTrait migrations = logger.getTreeTrait(MultiTypeBirthDeathLogger.TYPE_CHANGES_TRAIT);
        assertNotNull("the logger must publish " + MultiTypeBirthDeathLogger.HISTORY_TRAIT, history);

        int total = 0;
        for (int i = 0; i < tree.getNodeCount(); ++i) {
            NodeRef node = tree.getNode(i);
            if (tree.isRoot(node)) continue;
            NodeRef parent = tree.getParent(node);
            List<Event> events = parseHistory(history.getTraitString(tree, node));
            total += events.size();

            String above = (String) nodeType.getTrait(tree, parent);
            String below = (String) nodeType.getTrait(tree, node);

            if (events.isEmpty()) {
                assertEquals("a branch with no events cannot change type", above, below);
            } else {
                assertEquals("the oldest event must leave the parent's type",
                        above, events.get(0).from);
                assertEquals("the youngest event must arrive at this node's type",
                        below, events.get(events.size() - 1).to);
            }

            double previous = tree.getNodeHeight(parent);
            for (int k = 0; k < events.size(); ++k) {
                Event event = events.get(k);
                assertTrue("event heights must run from the parent end downwards, got "
                        + event.height + " after " + previous, event.height <= previous);
                if (k + 1 < events.size()) {
                    assertEquals("consecutive events must chain", event.to, events.get(k + 1).from);
                }
                previous = event.height;
            }
            if (!events.isEmpty() && tree.getNodeHeight(parent) > tree.getNodeHeight(node)) {
                assertTrue("events must sit above the node, got " + previous,
                        previous > tree.getNodeHeight(node));
            }

            assertEquals("the branch count must match the length of the realized history",
                    events.size(), ((Integer) migrations.getTrait(tree, node)).intValue());
        }
        return total;
    }

    public void testHistoryTraitIsAConsistentPath() throws Exception {
        MathUtils.setSeed(11);
        int seen = 0;
        for (int rep = 0; rep < 200; ++rep) {
            seen += checkHistoryTrait(new String[]{"A", "B", "A"}, 0.0, 0.1);
        }
        assertTrue("the drawn histories must contain events", seen > 0);
        System.out.println("  consistent-path check saw " + seen + " events over 200 draws");

        // The sampler works in ages measured from the process present, which sit a
        // finalSampleOffset above the tree's own node heights; the trait must report heights.
        int offsetSeen = 0;
        for (int rep = 0; rep < 200; ++rep) {
            offsetSeen += checkHistoryTrait(new String[]{"A", "B", "A"}, 0.75, 0.0);
        }
        assertTrue("the offset histories must contain events", offsetSeen > 0);
        System.out.println("  offset check saw " + offsetSeen + " events over 200 draws");
    }

    /**
     * A step the chain accepts redraws the history even when it touched neither the tree nor the
     * birth-death model: listening for model changes alone would leave the previous draw in place
     * and republish it at the next logged state.
     */
    public void testEveryAcceptedStepRedrawsTheHistory() throws Exception {
        MathUtils.setSeed(23);
        DefaultTreeModel tree = makeTree(new String[]{"1", "2", "3"}, new String[]{"A", "B", "A"});
        MultiTypeBirthDeathSerialSamplingModel mtModel = new MultiTypeBirthDeathSerialSamplingModel(
                "mtbdAccept", new String[]{"A", "B"}, "state",
                new Parameter.Default(new double[]{1.2, 1.0}), new Parameter.Default(new double[]{0.3, 0.3}),
                new Parameter.Default(new double[]{0.2, 0.2}), new Parameter.Default(new double[]{0.1, 0.1}),
                new Parameter.Default(new double[]{0.3, 0.3}), new Parameter.Default(new double[]{1.0, 1.0}),
                new Parameter.Default(new double[]{0.2, 0.2}), null, null, null, 0.0,
                new Parameter.Default(4.0), true, new double[]{0.0}, 0.0, 0.0, 0, 0, Units.Type.YEARS);
        SpeciationLikelihood likelihood = new SpeciationLikelihood(tree, mtModel, "mtAccept");
        MultiTypeBirthDeathLogger logger = new MultiTypeBirthDeathLogger(
                "accept", Collections.<Likelihood>singletonList(likelihood), true);
        NumberColumn total = columnsByName(logger).get("totalTypeChanges");
        assertNotNull("the history logger must publish totalTypeChanges", total);

        Set<Double> seen = new LinkedHashSet<Double>();
        for (int step = 0; step < 100; ++step) {
            seen.add(total.getDoubleValue());
            // A step that proposes nothing this logger listens to, then is accepted.
            likelihood.storeModelState();
            likelihood.acceptModelState();
        }
        System.out.println("  accepted-step redraw saw " + seen.size() + " distinct totals over 100 steps");
        assertTrue("an accepted step must redraw even when it touched nothing the logger listens to",
                seen.size() > 1);
    }

    private int eventsUnder(MultiTypeBirthDeathLogger.Events mode, String countTrait) throws Exception {
        DefaultTreeModel[] box = new DefaultTreeModel[1];
        MultiTypeBirthDeathLogger logger =
                historyLogger(new String[]{"A", "B", "A"}, 0.0, 0.4, box, mode);
        DefaultTreeModel tree = box[0];
        TreeTrait history = logger.getTreeTrait(MultiTypeBirthDeathLogger.HISTORY_TRAIT);
        TreeTrait count = logger.getTreeTrait(countTrait);
        assertNotNull(mode + " must publish " + countTrait, count);

        int total = 0;
        for (int i = 0; i < tree.getNodeCount(); ++i) {
            NodeRef node = tree.getNode(i);
            if (tree.isRoot(node)) continue;
            int events = parseHistory(history.getTraitString(tree, node)).size();
            assertEquals("the branch count must match the history length under " + mode,
                    events, ((Integer) count.getTrait(tree, node)).intValue());
            total += events;
        }
        return total;
    }

    /**
     * The selection governs what is reported, never what is drawn, so seeding the three runs
     * alike gives three views of one realized history: the two single-mechanism selections must
     * partition exactly what BOTH reports, branch by branch and in total.
     */
    public void testEventSelectionsPartitionTheHistory() throws Exception {
        final int replicates = 400;
        int migration = 0, crossBirth = 0, both = 0;
        for (int rep = 0; rep < replicates; ++rep) {
            long seed = 1000L + rep;
            MathUtils.setSeed(seed);
            int m = eventsUnder(MultiTypeBirthDeathLogger.Events.MIGRATION,
                    MultiTypeBirthDeathLogger.MIGRATIONS_TRAIT);
            MathUtils.setSeed(seed);
            int c = eventsUnder(MultiTypeBirthDeathLogger.Events.CROSS_BIRTH,
                    MultiTypeBirthDeathLogger.CROSS_BIRTHS_TRAIT);
            MathUtils.setSeed(seed);
            int b = eventsUnder(MultiTypeBirthDeathLogger.Events.BOTH,
                    MultiTypeBirthDeathLogger.TYPE_CHANGES_TRAIT);
            assertEquals("the two selections must partition the one realized history at seed " + seed,
                    b, m + c);
            migration += m;
            crossBirth += c;
            both += b;
        }
        System.out.println("  over " + replicates + " draws: migration = " + migration
                + ", crossBirth = " + crossBirth + ", both = " + both);
        assertTrue("each selection must report something", migration > 0 && crossBirth > 0);
        assertEquals("the totals must partition too", both, migration + crossBirth);
    }

    /**
     * The stem above the root carries type changes that count towards the logged total but that
     * no branch trait can reach, since a tree writer asks for those only below a parent.  With
     * the stem published as a node trait the tree file accounts for the total exactly.
     */
    public void testStemHistoryCompletesTheTotal() throws Exception {
        MathUtils.setSeed(31);
        int stemEvents = 0;
        final int replicates = 200;
        for (int rep = 0; rep < replicates; ++rep) {
            DefaultTreeModel[] box = new DefaultTreeModel[1];
            MultiTypeBirthDeathLogger logger = historyLogger(new String[]{"A", "B", "A"}, 0.0, 0.4, box);
            DefaultTreeModel tree = box[0];
            TreeTrait history = logger.getTreeTrait(MultiTypeBirthDeathLogger.HISTORY_TRAIT);
            TreeTrait stem = logger.getTreeTrait(MultiTypeBirthDeathLogger.STEM_HISTORY_TRAIT);
            NumberColumn total = columnsByName(logger).get("totalTypeChanges");
            assertNotNull("the logger must publish " + MultiTypeBirthDeathLogger.STEM_HISTORY_TRAIT, stem);

            int seen = 0;
            for (int i = 0; i < tree.getNodeCount(); ++i) {
                NodeRef node = tree.getNode(i);
                if (tree.isRoot(node)) continue;
                seen += parseHistory(history.getTraitString(tree, node)).size();
                assertNull("only the root carries a stem history",
                        stem.getTraitString(tree, node));
            }
            int onStem = parseHistory(stem.getTraitString(tree, tree.getRoot())).size();
            stemEvents += onStem;
            assertEquals("the branch histories plus the stem must account for the logged total",
                    (int) total.getDoubleValue(), seen + onStem);
        }
        assertTrue("the stem must carry events to make this test meaningful", stemEvents > 0);
        System.out.println("  stem carried " + stemEvents + " events over " + replicates + " draws");
    }

    /**
     * Two identities that hold exactly, with no Monte Carlo, and that pin the two columns the
     * count audit added.  The expected lineage-time on the sampled tree must sum over types to the
     * tree length plus the stem, because that time is spent in some type.  The expected births at
     * internal nodes, same-type and cross-type together, must sum to the number of internal nodes,
     * because every internal node is exactly one birth.  Neither identity can be seen through the
     * aggregate columns alone: births.X lumps its node term in with two unobservable ones, and
     * before the audit no column reported the observed lineage-time at all.
     */
    public void testAnalyticNodeAndTimeIdentities() throws Exception {
        final double origin = 4.0;
        DefaultTreeModel tree = makeTree(new String[]{"1", "2", "3"}, new String[]{"A", "B", "A"});

        MultiTypeBirthDeathSerialSamplingModel mtModel = new MultiTypeBirthDeathSerialSamplingModel(
                "mtbdIdentities", new String[]{"A", "B"}, "state",
                new Parameter.Default(new double[]{1.2, 1.0}), new Parameter.Default(new double[]{0.3, 0.3}),
                new Parameter.Default(new double[]{0.2, 0.2}), new Parameter.Default(new double[]{0.4, 0.4}),
                new Parameter.Default(new double[]{0.3, 0.3}), new Parameter.Default(new double[]{1.0, 1.0}),
                new Parameter.Default(new double[]{0.2, 0.2}), null, null, null, 0.0,
                new Parameter.Default(origin), true, new double[]{0.0}, 0.0, 0.0, 0, 0, Units.Type.YEARS);

        List<Likelihood> likelihoods = Collections.<Likelihood>singletonList(
                new SpeciationLikelihood(tree, mtModel, "mtIdentities"));
        Map<String, NumberColumn> c =
                columnsByName(new MultiTypeBirthDeathLogger("counts", likelihoods, false));

        double treeLength = 0.0;
        for (int i = 0; i < tree.getNodeCount(); ++i) {
            NodeRef node = tree.getNode(i);
            if (!tree.isRoot(node)) treeLength += tree.getBranchLength(node);
        }
        double stem = origin - tree.getNodeHeight(tree.getRoot());

        double time = c.get("time.A").getDoubleValue() + c.get("time.B").getDoubleValue();
        assertEquals("expected lineage-time must account for the sampled tree and its stem",
                treeLength + stem, time, 1.0e-6);

        double atNodes = c.get("births.A.atNodes").getDoubleValue()
                + c.get("births.B.atNodes").getDoubleValue()
                + c.get("transmissions.A.to.B.atNodes").getDoubleValue()
                + c.get("transmissions.B.to.A.atNodes").getDoubleValue();
        assertEquals("every internal node is exactly one birth",
                tree.getInternalNodeCount(), atNodes, 1.0e-6);

        System.out.println("  time identity: " + time + " vs " + (treeLength + stem)
                + "; node identity: " + atNodes + " vs " + tree.getInternalNodeCount());
    }

    public static Test suite() {
        return new TestSuite(MultiTypeBirthDeathLikelihoodTest.class);
    }
}
