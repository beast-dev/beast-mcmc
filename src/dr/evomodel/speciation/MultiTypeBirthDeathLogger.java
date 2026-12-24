/*
 * MultiTypeBirthDeathLogger.java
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

package dr.evomodel.speciation;

import dr.evolution.tree.NodeRef;
import dr.evolution.tree.Tree;
import dr.evolution.tree.TreeTrait;
import dr.evolution.tree.TreeTraitProvider;
import dr.inference.loggers.LogColumn;
import dr.inference.loggers.Loggable;
import dr.inference.loggers.NumberColumn;
import dr.inference.model.AbstractModel;
import dr.inference.model.Likelihood;
import dr.inference.model.Model;
import dr.inference.model.Variable;
import dr.math.MathUtils;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.function.DoubleSupplier;
import java.util.function.ToDoubleFunction;
import java.util.logging.Logger;

import static dr.evomodel.speciation.MultiTypeBirthDeathLikelihood.COUNT_HIDDEN_KEPT;
import static dr.evomodel.speciation.MultiTypeBirthDeathLikelihood.COUNT_HIDDEN_SAME;
import static dr.evomodel.speciation.MultiTypeBirthDeathLikelihood.COUNT_HIDDEN_SWITCH;
import static dr.evomodel.speciation.MultiTypeBirthDeathLikelihood.COUNT_MIGRATION;
import static dr.evomodel.speciation.MultiTypeBirthDeathLikelihood.COUNT_NODE_CROSS;
import static dr.evomodel.speciation.MultiTypeBirthDeathLikelihood.COUNT_NODE_SAME;
import static dr.evomodel.speciation.MultiTypeBirthDeathLikelihood.COUNT_OBSERVED_TIME;
import static dr.evomodel.speciation.MultiTypeBirthDeathLikelihood.COUNT_UNOBSERVED_CROSS;
import static dr.evomodel.speciation.MultiTypeBirthDeathLikelihood.COUNT_UNOBSERVED_DEATH;
import static dr.evomodel.speciation.MultiTypeBirthDeathLikelihood.COUNT_UNOBSERVED_MIGRATION;
import static dr.evomodel.speciation.MultiTypeBirthDeathLikelihood.COUNT_UNOBSERVED_SAME;
import static dr.evomodel.speciation.MultiTypeBirthDeathLikelihood.COUNT_UNOBSERVED_TIME;
import static dr.evomodel.speciation.MultiTypeBirthDeathLikelihood.COUNT_UNSAMPLED_AT_PRESENT;

/**
 * @author Yucai Shao
 */
public class MultiTypeBirthDeathLogger extends AbstractModel implements Loggable, TreeTraitProvider {

    public static final String HISTORY_PREFIX = "mtbdHistoryLogger";

    public static final String COUNTS_PREFIX = "mtbdEventCounts";

    public static final String NODE_TYPE_TRAIT = "mtbd.type";

    public static final String MIGRATIONS_TRAIT = "mtbd.migrations";

    public static final String CROSS_BIRTHS_TRAIT = "mtbd.crossBirths";

    public static final String TYPE_CHANGES_TRAIT = "mtbd.typeChanges";

    public static final String HISTORY_TRAIT = "mtbd.history";

    public static final String STEM_HISTORY_TRAIT = "mtbd.stemHistory";

    /**
     * Which type changes on the sampled tree this logger reports.  Migrations happen along a
     * branch; cross-type births happen either at a node, when both children are sampled, or
     * along a branch, when the sibling lineage left no sample.  Selecting one mechanism leaves
     * the reported path with gaps, so only BOTH yields a history that reads back as a
     * continuous walk from a parent's type to its child's.
     */
    public enum Events {
        MIGRATION("migration"),
        CROSS_BIRTH("crossBirth"),
        BOTH("both");

        private final String label;

        Events(String label) { this.label = label; }

        public String getLabel() { return label; }

        public boolean migrations() { return this != CROSS_BIRTH; }

        public boolean crossBirths() { return this != MIGRATION; }

        public static Events parse(String text) {
            for (Events value : values()) {
                if (value.label.equalsIgnoreCase(text)) return value;
            }
            throw new IllegalArgumentException("unknown event selection '" + text + "'; use "
                    + MIGRATION.label + ", " + CROSS_BIRTH.label + " or " + BOTH.label);
        }
    }

    private static final byte MIGRATION = 0, HIDDEN_BIRTH = 1;

    private final MultiTypeBirthDeathSerialSamplingModel model;
    private final List<Tree> trees;
    private final boolean histories;
    private final Events events;
    private final int typeCount;
    private boolean failed;
    private boolean warned;

    public MultiTypeBirthDeathLogger(String name, List<Likelihood> likelihoods, boolean histories) {
        this(name, likelihoods, histories, Events.BOTH);
    }

    public MultiTypeBirthDeathLogger(String name, List<Likelihood> likelihoods, boolean histories, Events events) {
        super(name);
        this.events = events;
        List<SpeciationLikelihood> leaves = MultiTypeBirthDeathSerialSamplingModel.speciationLikelihoods(likelihoods);
        this.model = (MultiTypeBirthDeathSerialSamplingModel) leaves.get(0).getSpeciationModel();
        this.trees = MultiTypeBirthDeathSerialSamplingModel.treesOf(leaves);
        if (histories && trees.size() != 1) {
            throw new IllegalArgumentException("a history logger takes one tree, not " + trees.size());
        }
        this.histories = histories;
        this.typeCount = model.getTypeCount();
        int routes = typeCount * (typeCount - 1);
        this.migrationCounts = histories ? new double[routes] : null;
        this.hiddenCrossBirths = histories ? new double[routes] : null;
        this.cladogeneticBirths = histories ? new double[routes] : null;
        this.timeInType = histories ? new double[typeCount] : null;
        this.integral = histories ? new double[typeCount] : null;
        this.extinction = histories ? new double[typeCount] : null;
        this.density = histories ? new double[typeCount] : null;
        this.generated = histories ? new double[typeCount] : null;
        this.shift = histories ? new double[typeCount] : null;
        this.jumpRates = histories ? new double[typeCount] : null;
        this.jumpWeights = histories ? new double[typeCount] : null;
        this.rootWeights = histories ? new double[typeCount] : null;
        this.pairWeights = histories ? new double[typeCount * typeCount] : null;
        this.readLower = histories ? new double[READ_SLOTS] : null;
        this.readUpper = histories ? new double[READ_SLOTS] : null;
        this.readBottom = histories ? new double[READ_SLOTS][] : null;
        this.readFirstBlock = histories ? new int[READ_SLOTS] : null;
        this.readPieces = histories ? new int[READ_SLOTS] : null;
        this.readKnot = histories ? new double[READ_SLOTS][][] : null;
        this.readLogScale = histories ? new double[READ_SLOTS][] : null;
        this.readTop = histories ? new double[READ_SLOTS][typeCount] : null;
        addModel(model);
        for (Tree tree : trees) {
            if (tree instanceof Model) addModel((Model) tree);
        }
        // Listening to the model and the trees invalidates the cache when they move, but an
        // accepted proposal that touched neither would otherwise leave the previous draw in
        // place and republish it.  Becoming a child of the likelihood puts this logger in the
        // chain's store/restore/accept recursion, so every step clears the cache exactly once.
        for (SpeciationLikelihood leaf : leaves) leaf.addModel(this);
    }

    public int getTreeCount() { return trees.size(); }

    @Override
    public LogColumn[] getColumns() {
        return histories ? historyColumns() : countColumns();
    }

    @Override
    public TreeTrait[] getTreeTraits() {
        return histories
                ? new TreeTrait[]{nodeTypeTrait, countTrait, historyTrait, stemHistoryTrait}
                : new TreeTrait[0];
    }

    @Override
    public TreeTrait getTreeTrait(String key) {
        for (TreeTrait trait : getTreeTraits()) if (trait.getTraitName().equals(key)) return trait;
        return null;
    }

    private void clear() {
        drawn = false;
        counts = null;
        failed = false;
    }

    private void warn(RuntimeException e) {
        if (warned) return;
        warned = true;
        String what = histories ? "the type history failed" : "the event counts failed";
        Logger.getLogger("dr.evomodel").info("WARNING: " + prefix() + ": " + what + " at this state (" + e
                + "); NaN is logged for it. This warning is given once.");
    }

    private String prefix() {
        if (getId() != null) return getId();
        return histories ? HISTORY_PREFIX : COUNTS_PREFIX;
    }

    private String label(int type) {
        return model.getTypeLabel(type);
    }

    @Override
    protected void handleModelChangedEvent(Model changed, Object object, int index) {
        clear();
    }

    @Override
    protected void handleVariableChangedEvent(Variable variable, int index, Variable.ChangeType type) {
        clear();
    }

    @Override
    protected void storeState() { }

    @Override
    protected void restoreState() {
        clear();
    }

    @Override
    protected void acceptState() {
        clear();
    }

    private double[][][] counts;

    private double[][][] currentCounts() {
        if (counts == null && !failed) {
            try {
                double[][][] all = new double[trees.size()][][];
                for (int t = 0; t < all.length; t++) all[t] = model.countEvents(trees.get(t));
                counts = all;
            } catch (RuntimeException e) {
                failed = true;
                warn(e);
            }
        }
        return counts;
    }

    private void add(List<LogColumn> columns, String label, final ToDoubleFunction<double[][]> value) {
        columns.add(new NumberColumn(label) {
            @Override
            public double getDoubleValue() {
                double[][][] c = currentCounts();
                if (c == null) return Double.NaN;
                double sum = value.applyAsDouble(c[0]);
                for (int t = 1; t < c.length; t++) sum += value.applyAsDouble(c[t]);
                return sum;
            }
        });
    }

    private static double pair(double[][] c, int row, int i, int j) {
        return c[row][i * c[COUNT_OBSERVED_TIME].length + j];
    }

    /**
     * Every cross-type birth from a type-i parent with a type-j cross offspring, wherever it sits.
     * Of the four summands only COUNT_NODE_CROSS and COUNT_HIDDEN_SWITCH change the type of a
     * lineage on the sampled tree, so a realized history's cladogeneticBirths and
     * hiddenCrossBirths converge to ".atNodes" and ".hiddenSwitch", never to this total.
     */
    static double transmissions(double[][] c, int i, int j) {
        return pair(c, COUNT_NODE_CROSS, i, j) + pair(c, COUNT_HIDDEN_SWITCH, i, j) + pair(c, COUNT_HIDDEN_KEPT, i, j)
                + pair(c, COUNT_UNOBSERVED_CROSS, i, j);
    }

    /**
     * Cross-type births on a sampled branch.  Only the COUNT_HIDDEN_SWITCH half changes the type
     * of the lineage you can see, so only that half leaves a jump in a realized history; the
     * COUNT_HIDDEN_KEPT half is the birth whose cross-type child is the one that went unsampled.
     * The ".hiddenSwitch" column reports the first half alone, which is what the history
     * logger's hiddenCrossBirths counts converge to.
     */
    static double transmissionsHiddenOnObserved(double[][] c, int i, int j) {
        return pair(c, COUNT_HIDDEN_SWITCH, i, j) + pair(c, COUNT_HIDDEN_KEPT, i, j);
    }

    /**
     * Every migration i to j in the whole process, sampled tree and unsampled parts together.  A
     * realized history sees only the first summand, so it converges to ".sampled" and not to this
     * column, whose suffix it otherwise shares: a history logger and a counts logger on the same
     * model emit "migrations.i.to.j" as two different quantities side by side.
     */
    static double migrations(double[][] c, int i, int j) {
        return pair(c, COUNT_MIGRATION, i, j) + pair(c, COUNT_UNOBSERVED_MIGRATION, i, j);
    }

     /**
      * Every SAME-type birth from a type-i parent.  Cross-type births are not here; they are in
      * transmissions(), so this column understates the births a type-i lineage initiates.  Of the
      * three summands only COUNT_NODE_SAME is an internal node of the sampled tree and so fixed by
      * a realization, which is why ".atNodes" reports it alone.
      */
    static double sameTypeBirths(double[][] c, int i) {
        return c[COUNT_NODE_SAME][i] + c[COUNT_HIDDEN_SAME][i] + c[COUNT_UNOBSERVED_SAME][i];
    }

    /**
     * COUNT_TIPS_NOT_REMOVED is computed by the sweep but deliberately has no column.  It is the
     * expected number of serially sampled tips the lineage survived, which is zero unless sampling
     * is serial and the treatment probability is below one, and no realization could be compared
     * against it: the sampled tree records that a tip was sampled, not that it continued.
     */
    private LogColumn[] countColumns() {
        String prefix = prefix();
        int d = model.getTypeCount();
        List<LogColumn> columns = new ArrayList<LogColumn>();
        for (int i = 0; i < d; i++) {
            for (int j = 0; j < d; j++) {
                if (i == j) continue;
                final int a = i, b = j;
                String route = label(i) + ".to." + label(j);
                if (model.isCladogenetic() && events.crossBirths()) {
                    String t = prefix + ".transmissions." + route;
                    add(columns, t, c -> transmissions(c, a, b));
                    add(columns, t + ".atNodes", c -> pair(c, COUNT_NODE_CROSS, a, b));
                    add(columns, t + ".hiddenOnSampled", c -> transmissionsHiddenOnObserved(c, a, b));
                    add(columns, t + ".hiddenSwitch", c -> pair(c, COUNT_HIDDEN_SWITCH, a, b));
                    add(columns, t + ".unsampled", c -> pair(c, COUNT_UNOBSERVED_CROSS, a, b));
                }
                if (events.migrations()) {
                    String m = prefix + ".migrations." + route;
                    add(columns, m, c -> migrations(c, a, b));
                    add(columns, m + ".sampled", c -> pair(c, COUNT_MIGRATION, a, b));
                    add(columns, m + ".unsampled", c -> pair(c, COUNT_UNOBSERVED_MIGRATION, a, b));
                }
            }
        }
        for (int i = 0; i < d; i++) {
            final int a = i;
            String births = prefix + ".births." + label(i);
            add(columns, births, c -> sameTypeBirths(c, a));
            add(columns, births + ".atNodes", c -> c[COUNT_NODE_SAME][a]);
            add(columns, births + ".hiddenOnSampled", c -> c[COUNT_HIDDEN_SAME][a]);
            add(columns, births + ".unsampled", c -> c[COUNT_UNOBSERVED_SAME][a]);
            add(columns, prefix + ".deaths." + label(i), c -> c[COUNT_UNOBSERVED_DEATH][a]);
            add(columns, prefix + ".unsampledAtPresent." + label(i), c -> c[COUNT_UNSAMPLED_AT_PRESENT][a]);
            add(columns, prefix + ".time." + label(i), c -> c[COUNT_OBSERVED_TIME][a]);
            add(columns, prefix + ".hiddenTime." + label(i), c -> c[COUNT_UNOBSERVED_TIME][a]);
        }
        return columns.toArray(new LogColumn[0]);
    }

    private boolean drawn;
    private int[] nodeType;
    private final double[] migrationCounts;
    private final double[] hiddenCrossBirths;
    private final double[] cladogeneticBirths;
    private final double[] timeInType;
    private int rootNode;
    private int rootType;
    private int totalMigrations;
    private boolean hasStem;
    private int[] branchTop;
    private int[] branchFirstJump;
    private int[] branchJumps;
    private double[] jumpAge = new double[16];
    private int[] jumpAbove = new int[16];
    private byte[] jumpMechanism = new byte[16];
    private int jumpCount;
    private double offset;

    private boolean current() {
        if (!drawn && !failed) {
            try {
                drawHistory();
            } catch (RuntimeException e) {
                failed = true;
                warn(e);
            }
        }
        return drawn;
    }

    private LogColumn column(String label, final DoubleSupplier value) {
        return new NumberColumn(label) {
            @Override
            public double getDoubleValue() {
                return current() ? value.getAsDouble() : Double.NaN;
            }
        };
    }

    private LogColumn[] historyColumns() {
        String prefix = prefix();
        boolean clado = model.isCladogenetic();
        List<LogColumn> columns = new ArrayList<LogColumn>();
        if (events.migrations()) {
            int route = 0;
            for (int i = 0; i < typeCount; i++) {
                for (int j = 0; j < typeCount; j++) {
                    if (i == j) continue;
                    final int r = route++;
                    columns.add(column(prefix + ".migrations." + label(i) + ".to." + label(j),
                            () -> migrationCounts[r]));
                }
            }
        }
        if (clado && events.crossBirths()) {
            for (int kind = 0; kind < 2; kind++) {
                String name = kind == 0 ? ".hiddenCrossBirths." : ".cladogeneticBirths.";
                final boolean hidden = kind == 0;
                int route = 0;
                for (int i = 0; i < typeCount; i++) {
                    for (int j = 0; j < typeCount; j++) {
                        if (i == j) continue;
                        final int r = route++;
                        columns.add(column(prefix + name + label(i) + ".to." + label(j),
                                () -> hidden ? hiddenCrossBirths[r] : cladogeneticBirths[r]));
                    }
                }
            }
        }
        for (int i = 0; i < typeCount; i++) {
            final int type = i;
            columns.add(column(prefix + ".time." + label(i), () -> timeInType[type]));
        }
        columns.add(column(prefix + ".rootType", () -> rootType));
        columns.add(column(prefix + ".total" + countName(), () -> selectedTotal()));
        return columns.toArray(new LogColumn[0]);
    }

    /** The name of what this logger counts, capitalised for use as a column suffix. */
    private String countName() {
        switch (events) {
            case MIGRATION: return "Migrations";
            case CROSS_BIRTH: return "CrossBirths";
            default: return "TypeChanges";
        }
    }

    /** The name of the per-branch count trait, which follows the event selection. */
    public String getCountTraitName() {
        switch (events) {
            case MIGRATION: return MIGRATIONS_TRAIT;
            case CROSS_BIRTH: return CROSS_BIRTHS_TRAIT;
            default: return TYPE_CHANGES_TRAIT;
        }
    }

    private double selectedTotal() {
        double total = events.migrations() ? totalMigrations : 0.0;
        if (events.crossBirths()) {
            for (double value : hiddenCrossBirths) total += value;
            for (double value : cladogeneticBirths) total += value;
        }
        return total;
    }

    private final TreeTrait nodeTypeTrait = new TreeTrait.S() {
        @Override
        public String getTraitName() { return NODE_TYPE_TRAIT; }

        @Override
        public Intent getIntent() { return Intent.NODE; }

        @Override
        public String getTrait(Tree t, NodeRef node) {
            return current() ? model.getTypeLabel(nodeType[node.getNumber()]) : null;
        }
    };

    private final TreeTrait countTrait = new TreeTrait.I() {
        @Override
        public String getTraitName() { return getCountTraitName(); }

        @Override
        public Intent getIntent() { return Intent.BRANCH; }

        @Override
        public Integer getTrait(Tree t, NodeRef node) {
            return current() ? Integer.valueOf(countAbove(t, node)) : null;
        }
    };

    private int countAbove(Tree tree, NodeRef node) {
        int number = node.getNumber();
        boolean stem = number == rootNode;
        int branch = stem ? nodeType.length : number;
        int first = branchFirstJump[branch];
        if (first < 0) return 0;
        int n = 0;
        for (int k = 0; k < branchJumps[branch]; k++) {
            if (selected(jumpMechanism[first + k])) n++;
        }
        if (events.crossBirths() && born(tree, node, stem, branch)) n++;
        return n;
    }

    private boolean selected(byte mechanism) {
        return mechanism == MIGRATION ? events.migrations() : events.crossBirths();
    }

    /** Whether the birth that started this branch changed type, leaving both children sampled. */
    private boolean born(Tree tree, NodeRef node, boolean stem, int branch) {
        return !stem && nodeType[tree.getParent(node).getNumber()] != branchTop[branch];
    }

    private final TreeTrait historyTrait = new TreeTrait.SA() {
        @Override
        public String getTraitName() { return HISTORY_TRAIT; }

        @Override
        public Intent getIntent() { return Intent.BRANCH; }

        @Override
        public boolean getFormatAsArray() { return true; }

        @Override
        public String[] getTrait(Tree t, NodeRef node) {
            return current() ? historyAbove(t, node) : null;
        }
    };

    /**
     * The realized type changes on the branch above a node, oldest first, each written as
     * "{height,from,to}" with "to" the type on the younger side.  Oldest first is the order the
     * analyzers expect -- Branch2dRateToGrid.setUpHistory asserts the first entry leaves the
     * parent's state -- and sampleBranch already fills the jump arrays from the older end
     * downwards, so no reversal is applied.  Ages are shifted by the final-sample offset because
     * the analyzers compare the times against tree node heights.
     *
     * The layout matches those tools; the trait NAME deliberately does not.
     * TreeMarkovJumpHistoryAnalyzer, TaxaMarkovJumpHistoryAnalyzer, TreeStateTimeSummarizer and
     * PersistenceSummarizer each hard-code "history" with no option to override it, so pointed at
     * a tree file logged under this name they report no jumps at all, silently and without error.
     * To feed them, log the branch through a trait element carrying tag="history", as
     * tests/TestXML/testMultiTypeBirthDeathHistory.xml does.  The name is kept distinct here so a
     * tree logged with both this and a Markov-jump history does not collide on one attribute.
     */
    private String[] historyAbove(Tree tree, NodeRef node) {
        // A tree writer asks for a branch trait only where there is a parent, so the root never
        // reaches this through historyTrait; stemHistoryTrait is a node trait for that reason and
        // is the only caller that arrives here with the root.
        int number = node.getNumber();
        boolean stem = number == rootNode;
        int branch = stem ? nodeType.length : number;
        int first = branchFirstJump[branch];
        if (first < 0) return null;

        List<String> out = new ArrayList<String>();
        // A cross-type birth at the node starts this branch in a type its parent never held.
        // That change belongs to the branch's older endpoint; without it the path breaks there.
        if (events.crossBirths() && born(tree, node, stem, branch)) {
            NodeRef parent = tree.getParent(node);
            out.add(event(tree.getNodeHeight(parent), nodeType[parent.getNumber()], branchTop[branch]));
        }
        for (int k = 0; k < branchJumps[branch]; k++) {
            if (!selected(jumpMechanism[first + k])) continue;
            out.add(event(jumpAge[first + k] - offset, jumpAbove[first + k], typeBelow(branch, k)));
        }
        return out.toArray(new String[0]);
    }

    /**
     * The stem above the root, which is sampled and tallied whenever the model has an origin but
     * which no branch trait can reach: a tree writer asks for those only below a parent.  Without
     * this the stem's type changes would count towards the logged total while appearing nowhere
     * in the tree file.  Null everywhere but the root, and where there is no origin.
     */
    private final TreeTrait stemHistoryTrait = new TreeTrait.SA() {
        @Override
        public String getTraitName() { return STEM_HISTORY_TRAIT; }

        @Override
        public Intent getIntent() { return Intent.NODE; }

        @Override
        public boolean getFormatAsArray() { return true; }

        @Override
        public String[] getTrait(Tree t, NodeRef node) {
            if (!current() || node.getNumber() != rootNode || !hasStem) return null;
            return historyAbove(t, node);
        }
    };

    /**
     * One event as "{height,from,to}".  The height is appended as a double so that it always
     * carries a decimal point: NexusImporter reads a bare integer back as an Integer, and every
     * reader of this trait casts the field to Double.
     */
    private String event(double height, int from, int to) {
        return "{" + height + "," + label(from) + "," + label(to) + "}";
    }

    private static final int READ_SLOTS = 2;

    private MultiTypeBirthDeathFlowTable table;
    private double[][] readWeights;

    private final double[] integral;
    private final double[] extinction;
    private final double[] density;
    private final double[] generated;
    private final double[] shift;
    private final double[] jumpRates;
    private final double[] jumpWeights;
    private final double[] rootWeights;
    private final double[] pairWeights;

    private final double[] readLower;
    private final double[] readUpper;
    private final double[][] readBottom;
    private final int[] readFirstBlock;
    private final int[] readPieces;
    private final double[][][] readKnot;
    private final double[][] readLogScale;
    private final double[][] readTop;

    void drawHistory() {
        drawn = false;
        Tree tree = trees.get(0);
        MultiTypeBirthDeathLikelihood core = model.historyPass(tree);
        offset = core.getOffset();
        table = core.getTable();
        try {
            readWeights = table.newReadWeights();
            sample(core, core.getDensities(), core.getRootPrior(), tree.getNodeCount(), core.getOriginAge());
            tally(core, core.getOriginAge());
            foldSampledAncestorTips(tree, core);
        } finally {
            table = null;
            readWeights = null;
            Arrays.fill(readBottom, null);
        }
        drawn = true;
    }

    private void sample(MultiTypeBirthDeathLikelihood core, double[][] density, double[] rootPrior,
                        int nodeCount, double originAge) {
        if (nodeType == null || nodeType.length != nodeCount) {
            nodeType = new int[nodeCount];
            branchTop = new int[nodeCount + 1];
            branchFirstJump = new int[nodeCount + 1];
            branchJumps = new int[nodeCount + 1];
        }
        Arrays.fill(nodeType, 0);
        Arrays.fill(branchTop, 0);
        Arrays.fill(branchFirstJump, -1);
        Arrays.fill(branchJumps, 0);
        jumpCount = 0;
        hasStem = false;

        int operationCount = core.getOperationCount();
        rootNode = core.postorder[operationCount - 1];
        if (originAge > 0.0) {
            openBranch(0, core.age[rootNode], originAge, density[rootNode]);
            double[] top = readTop[0];
            for (int i = 0; i < typeCount; i++) rootWeights[i] = rootPrior[i] * positive(top[i]);
            int start = pick(rootWeights);
            if (start < 0) throw new IllegalStateException("no type has positive weight at the root");
            hasStem = true;
            nodeType[rootNode] = sampleBranch(0, start, nodeCount);
        } else {
            for (int i = 0; i < typeCount; i++) rootWeights[i] = rootPrior[i] * positive(density[rootNode][i]);
            int start = pick(rootWeights);
            if (start < 0) throw new IllegalStateException("no type has positive weight at the root");
            nodeType[rootNode] = start;
        }

        boolean cladogenetic = table.isCladogenetic();
        for (int o = operationCount - 1; o >= 0; o--) {
            int node = core.postorder[o];
            int kind = core.kind[node];
            int top = nodeType[node];
            if (kind != MultiTypeBirthDeathLikelihood.BIRTH && !allows(core.type[node], top)) {
                throw new IllegalStateException("mapped history contradicts the type of node " + node);
            }
            int children = core.childCount[node];
            for (int c = 0; c < children; c++) {
                int child = core.child[node][c];
                openBranch(c, core.childAge[node][c], core.age[node], density[child]);
            }

            int[] start = new int[children];
            Arrays.fill(start, top);
            if (cladogenetic && kind == MultiTypeBirthDeathLikelihood.BIRTH && children == 2) {
                double[] first = readTop[0], second = readTop[1];
                for (int a = 0; a < typeCount; a++) {
                    for (int b = 0; b < typeCount; b++) {
                        pairWeights[a * typeCount + b] = table.birthPairRate(core.epoch[node], top, a, b)
                                * positive(first[a]) * positive(second[b]);
                    }
                }
                int pair = pick(pairWeights);
                if (pair >= 0) {
                    start[0] = pair / typeCount;
                    start[1] = pair % typeCount;
                }
            }

            for (int c = 0; c < children; c++) {
                int child = core.child[node][c];
                nodeType[child] = sampleBranch(c, start[c], child);
            }
        }
    }

    private static boolean allows(int code, int type) {
        return code >= 0 ? type == code : (MultiTypeBirthDeathLikelihood.allowedTypes(code) >> type & 1) == 1;
    }

    private void openBranch(int slot, double lower, double upper, double[] bottom) {
        readLower[slot] = lower;
        readUpper[slot] = upper;
        readBottom[slot] = bottom;
        double[] top = readTop[slot];
        if (!(upper > lower)) {
            readFirstBlock[slot] = -1;
            readPieces[slot] = 0;
            System.arraycopy(bottom, 0, top, 0, typeCount);
            return;
        }
        int firstBlock = table.blockForLower(lower);
        int pieces = table.blockForUpper(upper) - firstBlock + 1;
        readFirstBlock[slot] = firstBlock;
        readPieces[slot] = pieces;
        if (readKnot[slot] == null || readKnot[slot].length < pieces) {
            readKnot[slot] = new double[pieces][typeCount];
            readLogScale[slot] = new double[pieces];
        }
        double[][] knot = readKnot[slot];
        double[] logScale = readLogScale[slot];
        table.readInverse(firstBlock, lower, bottom, knot[0], readWeights);
        logScale[0] = normalise(knot[0]);
        for (int p = 1; p < pieces; p++) {
            int block = firstBlock + p - 1;
            table.readForward(block, table.blockEnd(block), knot[p - 1], knot[p], readWeights);
            logScale[p] = logScale[p - 1] + normalise(knot[p]);
        }
        table.readForward(firstBlock + pieces - 1, upper, knot[pieces - 1], top, readWeights);
    }

    private double pieceLower(int slot, int p) {
        return Math.max(readLower[slot], table.blockStart(readFirstBlock[slot] + p));
    }

    private double pieceUpper(int slot, int p) {
        return Math.min(readUpper[slot], table.blockEnd(readFirstBlock[slot] + p));
    }

    private int pieceEpoch(int slot, int p) {
        return table.blockEpoch(readFirstBlock[slot] + p);
    }

    private double readAt(int slot, int p, double age, double[] out) {
        if (p == 0 && age == readLower[slot]) {
            System.arraycopy(readBottom[slot], 0, out, 0, typeCount);
            return 0.0;
        }
        table.readForward(readFirstBlock[slot] + p, age, readKnot[slot][p], out, readWeights);
        return readLogScale[slot][p];
    }

    private int sampleBranch(int slot, int top, int branch) {
        branchTop[branch] = top;
        branchFirstJump[branch] = jumpCount;
        branchJumps[branch] = 0;
        int state = top;
        double target = MathUtils.nextExponential(1.0);
        if (readPieces[slot] == 0) return state;
        int piece = readPieces[slot] - 1;
        double age = readUpper[slot];
        double logAtStart = logDensity(slot, piece, age, state);
        while (true) {
            boolean forced = logAtStart == Double.NEGATIVE_INFINITY;
            int found = forced ? piece : -1;
            double crossing = age;
            if (!forced) {
                double remaining = target;
                for (int p = piece; p >= 0; p--) {
                    int epoch = pieceEpoch(slot, p);
                    if (noOutgoingRate(epoch, state)) continue;
                    double pieceTop = p == piece ? age : pieceUpper(slot, p);
                    double logTop = p == piece ? logAtStart : logDensity(slot, p, pieceTop, state);
                    double lower = pieceLower(slot, p);
                    double hazard = hazard(epoch, state, lower, pieceTop, logDensity(slot, p, lower, state), logTop);
                    if (!(hazard < remaining)) {
                        found = p;
                        crossing = solve(slot, p, epoch, state, lower, pieceTop, logTop, remaining);
                        break;
                    }
                    remaining -= hazard;
                }
                if (found < 0) return state;
            }

            int epoch = pieceEpoch(slot, found);
            double logScale = readAt(slot, found, crossing, density);
            table.getExtinctionHermite(crossing, extinction);
            for (int j = 0; j < typeCount; j++) {
                jumpRates[j] = j == state ? 0.0 : table.getMigrationRate(epoch, state, j)
                        + table.getCrossBirthRate(epoch, state, j) * extinction[state];
                jumpWeights[j] = jumpRates[j] * positive(density[j]);
            }
            int next = pick(jumpWeights);
            double mechanism = MathUtils.nextDouble();
            target = MathUtils.nextExponential(1.0);
            if (next >= 0) {
                byte how = mechanism * jumpRates[next] < table.getMigrationRate(epoch, state, next)
                        ? MIGRATION : HIDDEN_BIRTH;
                addJump(branch, crossing, state, how);
                state = next;
            } else if (forced) {
                throw new IllegalStateException("no jump target for type " + state + " at age " + crossing);
            }
            piece = found;
            age = crossing;
            logAtStart = log(density[state]) + logScale;
        }
    }

    private void addJump(int branch, double age, int above, byte how) {
        if (jumpCount == jumpAge.length) {
            jumpAge = Arrays.copyOf(jumpAge, 2 * jumpCount);
            jumpAbove = Arrays.copyOf(jumpAbove, 2 * jumpCount);
            jumpMechanism = Arrays.copyOf(jumpMechanism, 2 * jumpCount);
        }
        jumpAge[jumpCount] = age;
        jumpAbove[jumpCount] = above;
        jumpMechanism[jumpCount] = how;
        jumpCount++;
        branchJumps[branch]++;
    }

    private double solve(int slot, int p, int epoch, int i, double lower, double upper, double logUpper,
                         double remaining) {
        double lo = lower, hi = upper;
        double t = 0.5 * (lo + hi);
        for (int iteration = 0; iteration < 100 && hi - lo > 1e-13 * Math.max(1.0, hi); iteration++) {
            double logAtT = logDensity(slot, p, t, i);
            double excess = hazard(epoch, i, t, upper, logAtT, logUpper) - remaining;
            if (!(excess < 0.0)) lo = t; else hi = t;
            if (Math.abs(excess) < 1e-12) break;

            table.getExtinctionHermite(t, extinction);
            table.generatorShift(epoch, extinction, shift);
            table.applyGenerator(epoch, extinction, shift, density, generated);
            double slope = table.generatorDiagonal(epoch, extinction, i) - generated[i] / density[i];
            double next = slope != 0.0 && !Double.isInfinite(logAtT) ? t - excess / slope : Double.NaN;
            t = (next > lo && next < hi) ? next : 0.5 * (lo + hi);
        }
        return t;
    }

    private double hazard(int epoch, int i, double lower, double upper, double logLower, double logUpper) {
        table.getExtinctionIntegral(lower, upper, integral);
        double value = table.getTotalRate(epoch, i) * (upper - lower)
                - 2.0 * table.getBirthRate(epoch, i) * integral[i];
        if (table.isCladogenetic()) {
            for (int k = 0; k < typeCount; k++) {
                if (k != i) value -= table.getCrossBirthRate(epoch, i, k) * integral[k];
            }
        }
        return value - logLower + logUpper;
    }

    private double logDensity(int slot, int p, double age, int i) {
        double logScale = readAt(slot, p, age, density);
        return log(density[i]) + logScale;
    }

    boolean noOutgoingRate(int epoch, int i) {
        double out = 0.0;
        for (int j = 0; j < typeCount; j++) {
            if (j != i) {
                out += table.getMigrationRate(epoch, i, j) + table.getCrossBirthRate(epoch, i, j);
            }
        }
        return out == 0.0;
    }

    private double normalise(double[] x) {
        double sum = 0.0;
        for (int i = 0; i < typeCount; i++) sum += Math.abs(x[i]);
        if (!(sum > 0.0) || Double.isInfinite(sum)) return Double.NEGATIVE_INFINITY;
        for (int i = 0; i < typeCount; i++) x[i] /= sum;
        return Math.log(sum);
    }

    private static double positive(double x) {
        return x > 0.0 ? x : 0.0;
    }

    private static double log(double x) {
        return x > 0.0 ? Math.log(x) : Double.NEGATIVE_INFINITY;
    }

    static int pick(double[] weights) {
        double total = 0.0;
        for (double w : weights) total += w;
        double u = MathUtils.nextDouble() * total;
        for (int i = 0; i < weights.length; i++) {
            u -= weights[i];
            if (u <= 0.0 && weights[i] > 0.0) return i;
        }
        for (int i = weights.length - 1; i >= 0; i--) if (weights[i] > 0.0) return i;
        return -1;
    }

    private void tally(MultiTypeBirthDeathLikelihood core, double originAge) {
        Arrays.fill(migrationCounts, 0.0);
        Arrays.fill(hiddenCrossBirths, 0.0);
        Arrays.fill(cladogeneticBirths, 0.0);
        Arrays.fill(timeInType, 0.0);
        rootType = nodeType[rootNode];

        int total = 0;
        int operationCount = core.getOperationCount();
        for (int o = 0; o < operationCount; o++) {
            int node = core.postorder[o];
            int parent = nodeType[node];
            for (int c = 0; c < core.childCount[node]; c++) {
                int branch = core.child[node][c];
                if (branchTop[branch] != parent) cladogeneticBirths[route(parent, branchTop[branch], typeCount)] += 1;
                total += tallyBranch(branch, core.age[node], core.childAge[node][c]);
            }
        }
        if (hasStem) total += tallyBranch(nodeType.length, originAge, core.age[rootNode]);
        totalMigrations = total;
    }

    private int tallyBranch(int branch, double upper, double lower) {
        int migrationCount = 0;
        double age = upper;
        int first = branchFirstJump[branch];
        for (int k = 0; k < branchJumps[branch]; k++) {
            int above = jumpAbove[first + k];
            int route = route(above, typeBelow(branch, k), typeCount);
            timeInType[above] += age - jumpAge[first + k];
            if (jumpMechanism[first + k] == MIGRATION) {
                migrationCounts[route] += 1;
                migrationCount++;
            } else {
                hiddenCrossBirths[route] += 1;
            }
            age = jumpAge[first + k];
        }
        timeInType[bottomType(branch)] += age - lower;
        return migrationCount;
    }

    private int typeBelow(int branch, int k) {
        return k + 1 < branchJumps[branch] ? jumpAbove[branchFirstJump[branch] + k + 1] : bottomType(branch);
    }

    private int bottomType(int branch) {
        return branch == nodeType.length ? nodeType[rootNode] : nodeType[branch];
    }

    private static int route(int from, int to, int typeCount) {
        return from * (typeCount - 1) + (to > from ? to - 1 : to);
    }

    private void foldSampledAncestorTips(Tree tree, MultiTypeBirthDeathLikelihood core) {
        int operationCount = core.getOperationCount();
        for (int o = 0; o < operationCount; o++) {
            int number = core.postorder[o];
            if (core.kind[number] != MultiTypeBirthDeathLikelihood.SAMPLED_ANCESTOR) continue;
            NodeRef node = tree.getNode(number);
            for (int k = 0; k < tree.getChildCount(node); k++) {
                int child = tree.getChild(node, k).getNumber();
                if (child != core.child[number][0]) nodeType[child] = nodeType[number];
            }
        }
    }
}
