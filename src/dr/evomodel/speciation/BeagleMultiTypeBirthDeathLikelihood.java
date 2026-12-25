/*
 * BeagleMultiTypeBirthDeathLikelihood.java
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

import beagle.Beagle;
import beagle.BeagleErrorCode;
import beagle.BeagleException;
import beagle.BeagleFactory;
import beagle.BeagleFlag;
import beagle.BeagleInfo;
import beagle.InstanceDetails;
import beagle.ResourceDetails;
import beagle.mtbd.BeagleMtbd;
import beagle.mtbd.MtbdFactory;
import dr.evolution.tree.NodeRef;
import dr.evolution.tree.Tree;
import dr.evomodel.treedatalikelihood.BeagleFunctionality;
import dr.inference.model.Model;
import dr.inference.model.ModelListener;

import java.util.Arrays;
import java.util.Collections;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.logging.Logger;

/**
 * @author Yucai Shao
 */
final class BeagleMultiTypeBirthDeathLikelihood extends MultiTypeBirthDeathLikelihood {

    private static final Logger LOGGER = Logger.getLogger("dr.evomodel");
    private static final Set<String> LOGGED = Collections.synchronizedSet(new HashSet<String>());

    private static final String RESOURCE_ORDER = "beagle.resource.order";
    private static final String RESOURCE_ASKED = "beagle.resource.asked";
    private static final String PREFERRED_FLAGS = "beagle.preferred.flags";
    private static final String REQUIRED_FLAGS = "beagle.required.flags";
    private static final String THREAD_COUNT = "beagle.thread.count";
    private static final String THREADING_TYPE = "beagle.threading.type";

    private static final long GPU_BITS = BeagleFlag.PROCESSOR_GPU.getMask() | BeagleFlag.FRAMEWORK_CUDA.getMask()
            | BeagleFlag.FRAMEWORK_OPENCL.getMask();
    private static final long THREADING_BITS = BeagleFlag.THREADING_CPP.getMask()
            | BeagleFlag.THREADING_OPENMP.getMask() | BeagleFlag.THREADING_NONE.getMask();
    private static final int ARITHMETIC = BeagleMtbd.ARITHMETIC_FAST;
    private static final int PROBE_NODES = 8;

    private static final int NO_ERROR = BeagleErrorCode.NO_ERROR.getErrCode();

    private static final int HEADER = 6, OP_INTS = 7, OP_AGES = 3;
    private static final int OPERATIONS = 0, LEAVES = 1, SAMPLED_ANCESTORS = 2, ROOT_NODE = 3, ORDERED = 4,
            TOP_TERM = 5;
    private static final int ROOT_AGE = 0, ORIGIN_AGE = 1, OFFSET = 2, TOLERANCE = 3, MAX_ANCESTOR_GAP = 4,
            MIN_SEPARATE_GAP = 5;

    private final int typeCount, epochCount;
    private final boolean cladogenetic;
    private final BeagleMultiTypeBirthDeathLikelihood owner;

    private int[] resourceList;
    private long preferenceFlags, requirementFlags;
    private int threadCount = -1;
    private boolean gpuAsked;
    private final int[] rateBuffers;

    private BeagleMtbd beagle;
    private int forwardCapacity, operationCapacity, tableNodeCapacity, pointCapacity, treeCapacity, adjointBase;
    private MultiTypeBirthDeathFlowTable builtTable;
    private double[][] builtTreatment;
    private long generation;
    private boolean engineLogged;
    private int slotCount, slotEnd;
    private double[][] priorsUploaded = new double[0][];
    private double[] pointSourceCopy, slopeSourceCopy;

    private BeagleMultiTypeBirthDeathLikelihood[] forwardMembers;
    private long[] forwardStamps;
    private long forwardGeneration = -1;
    private double[] forwardLogL;

    private int[] forestOps = new int[0], forestTrees = new int[0];
    private double[] forestOpAges = new double[0], forestTreeAges = new double[0];

    private int slotIndex = -1, slotBase, n, stemRow;
    private int[] tipMasks;
    private long tipMasksGeneration = -1;

    private int[] half;
    private int[] nodeRows;
    private byte[] kindOf;
    private int halvesVersion;

    private boolean resident, stemValid;
    private long residentGeneration;
    private Tree residentTree, lastTree;
    private int[] residentTips, lastTips;
    private double residentOrigin, residentOffset, residentLogL = Double.NaN;
    private MultiTypeBirthDeathFlowTable residentTable;
    private double[][] residentTreatment;
    private double[] residentPrior;

    private boolean storePending;
    private boolean opsFiltered;
    private int[] segmentNodeRows;
    private byte[] recordActive;
    // Whether this slot's rows can be trusted to match the current half[] configuration. The
    // gradient paths switch every node at once and rebuild every row, so a pass that aborts
    // part-way leaves spare rows that the engine still marks valid from an older state, and a
    // later partial pass would reuse those stale densities. Rows dropped wholesale by a
    // flow-table rebuild are a separate matter, caught by comparing recordGeneration.
    private boolean rowsValid;
    private long recordGeneration = -1;
    private boolean[] switched;
    private int[] switchedList, storedNodeRows;
    private int switchedCount;
    private byte[] storedKindOf;
    private boolean storedResident;
    private long storedResidentGeneration;
    private Tree storedResidentTree;
    private int[] storedResidentTips;
    private double storedResidentOrigin, storedResidentOffset, storedResidentLogL = Double.NaN;
    private MultiTypeBirthDeathFlowTable storedResidentTable;
    private double[][] storedResidentTreatment;
    private double[] storedResidentPrior;

    private int[] recordInts;
    private double[] recordAges;
    private Tree recordTree;
    private int[] recordTips;
    private double[] recordChangeTimes;
    private boolean[] recordRho;
    private boolean recordsDirty = true, treeChangedSinceStore;
    private int[] storedRecordInts;
    private double[] storedRecordAges;
    private Tree storedRecordTree;
    private int[] storedRecordTips;
    private double[] storedRecordChangeTimes;
    private boolean[] storedRecordRho;
    // Rolled back with the bundle above: each describes the operation list in storedRecordInts,
    // and a list paired with another pass's metadata is silently wrong rather than loud.
    private boolean storedOpsFiltered;
    private byte[] storedRecordActive;
    private long storedRecordGeneration;
    private boolean storedRowsValid;
    private Model listenedTree;
    private final ModelListener treeListener = new ModelListener() {
        @Override
        public void modelChangedEvent(Model model, Object object, int index) {
            recordsDirty = true;
            treeChangedSinceStore = true;
        }

        @Override
        public void modelRestored(Model model) {
            recordsDirty = true;
        }
    };

    private int[] segmentOps, segmentTree;
    private int[] segmentAmbiguous;
    private double[] segmentOpAges, segmentTreeAges;
    private int segmentAmbiguousCount, segmentHalves, segmentBase;
    private int[] segmentSource;
    private long segmentStamp;

    private MultiTypeBirthDeathLikelihood plainCore;
    private final Object plainCoreLock = new Object();

    BeagleMultiTypeBirthDeathLikelihood(int typeCount, int epochCount, boolean cladogenetic) {
        super(typeCount, epochCount, cladogenetic);
        this.typeCount = typeCount;
        this.epochCount = epochCount;
        this.cladogenetic = cladogenetic;
        this.owner = this;
        this.rateBuffers = new int[]{epochCount, cladogenetic ? 1 : 0, 0, 0, cladogenetic ? epochCount : Beagle.NONE};
    }

    private BeagleMultiTypeBirthDeathLikelihood(BeagleMultiTypeBirthDeathLikelihood owner) {
        super(owner.typeCount, owner.epochCount, owner.cladogenetic);
        this.typeCount = owner.typeCount;
        this.epochCount = owner.epochCount;
        this.cladogenetic = owner.cladogenetic;
        this.owner = owner;
        this.rateBuffers = owner.rateBuffers;
    }

    static BeagleMultiTypeBirthDeathLikelihood create(int typeCount, int epochCount, boolean cladogenetic,
                                                          MultiTypeBirthDeathLikelihood first) {
        if (first != null) {
            if (!(first instanceof BeagleMultiTypeBirthDeathLikelihood)) return null;
            return new BeagleMultiTypeBirthDeathLikelihood(((BeagleMultiTypeBirthDeathLikelihood) first).owner);
        }
        if (typeCount < 2) {
            // A property of the model, not of the installation: asking for BEAGLE cannot make a
            // one-type analysis use it, so this stays a warning even when BEAGLE was requested.
            return refuse("the native MTBD engine needs at least two types", true);
        }
        if (!BeagleFunctionality.IS_MTBD_SUPPORTED()) {
            return refuse("it needs native BEAGLE 4.2.0 or later, and found " + BeagleInfo.getVersion(), false);
        }
        BeagleMultiTypeBirthDeathLikelihood candidate =
                new BeagleMultiTypeBirthDeathLikelihood(typeCount, epochCount, cladogenetic);
        String reason = candidate.selectResource();
        if (reason != null) return refuse(reason, false);
        return candidate;
    }

    /**
     * Reports that the native engine cannot be used. Falling back to Java quietly is a trap: the
     * run still produces correct numbers, so the only clue is that it is no faster than Java, and
     * that is easy to miss. When BEAGLE was explicitly requested this therefore stops the run,
     * unless the obstacle is the model itself rather than the installation.
     */
    static BeagleMultiTypeBirthDeathLikelihood refuse(String reason, boolean modelLimitation) {
        String what = "MTBD likelihood and gradients through BEAGLE are not available (" + reason + ")";
        if (resourceAsked() && !modelLimitation) {
            throw new RuntimeException(what + ". BEAGLE was requested on the command line (-beagle_CPU, "
                    + "-beagle_GPU, -beagle_cuda or -beagle_opencl). Run with --java to use the Java "
                    + "implementation instead, which gives the same answer.");
        }
        logOnce("  " + what + ", so using Java");
        return null;
    }

    static boolean resourceAsked() {
        return !BeagleFunctionality.parseSystemPropertyIntegerArray(RESOURCE_ORDER).isEmpty()
                || Boolean.getBoolean(RESOURCE_ASKED);
    }

    private String selectResource() {
        readOptions();
        String reason = probe();
        if (reason != null && gpuAsked) {
            String request = describeRequest();
            preferCpu();
            String cpuReason = probe();
            if (cpuReason != null) return "GPU: " + reason + "; CPU: " + cpuReason;
            logOnce("  MTBD likelihood and gradients through BEAGLE run on the CPU: a GPU was asked for (" + request
                    + "), but BEAGLE gave no MTBD instance there (" + reason + ")");
            return null;
        }
        if (reason == null && !gpuAsked && threadCount > 1) requireOpenMP();
        return reason;
    }

    private void readOptions() {
        List<Integer> order = BeagleFunctionality.parseSystemPropertyIntegerArray(RESOURCE_ORDER);
        List<Long> preferred = BeagleFunctionality.parseSystemPropertyLongArray(PREFERRED_FLAGS);
        List<Long> required = BeagleFunctionality.parseSystemPropertyLongArray(REQUIRED_FLAGS);
        resourceList = null;
        preferenceFlags = 0;
        requirementFlags = BeagleFlag.EIGEN_COMPLEX.getMask();
        if (order.size() > 0) {
            resourceList = new int[]{order.get(0), 0};
            if (resourceList[0] > 0) preferenceFlags |= BeagleFlag.PROCESSOR_GPU.getMask();
        }
        if (preferred.size() > 0) preferenceFlags = preferred.get(0);
        if (required.size() > 0) requirementFlags = required.get(0);
        preferenceFlags &= ~BeagleFlag.PRECISION_SINGLE.getMask();
        preferenceFlags |= BeagleFlag.PRECISION_DOUBLE.getMask();
        requirementFlags &= ~BeagleFlag.PRECISION_SINGLE.getMask();
        requirementFlags |= MtbdFactory.MTBD_FLAGS;

        threadCount = -1;
        String count = System.getProperty(THREAD_COUNT);
        if (count != null && !count.trim().isEmpty()) threadCount = Integer.parseInt(count.trim());
        String threading = System.getProperty(THREADING_TYPE);
        if (threading != null) {
            preferenceFlags &= ~THREADING_BITS;
            if (threading.equalsIgnoreCase("openmp")) {
                preferenceFlags |= BeagleFlag.THREADING_OPENMP.getMask();
            } else if (threading.equalsIgnoreCase("cpp")) {
                preferenceFlags |= BeagleFlag.THREADING_CPP.getMask();
            } else {
                preferenceFlags |= BeagleFlag.THREADING_NONE.getMask();
            }
        } else if (threadCount == 0 || threadCount == 1) {
            preferenceFlags = (preferenceFlags & ~THREADING_BITS) | BeagleFlag.THREADING_NONE.getMask();
        } else if (threadCount > 1) {
            preferenceFlags = (preferenceFlags & ~THREADING_BITS) | BeagleFlag.THREADING_OPENMP.getMask();
        }

        gpuAsked = (resourceList == null && (preferenceFlags & GPU_BITS) != 0)
                || (resourceList != null && resourceList[0] > 0);
        if (gpuAsked) {
            preferenceFlags &= ~(BeagleFlag.VECTOR_SSE.getMask() | BeagleFlag.THREADING_CPP.getMask()
                    | BeagleFlag.THREADING_OPENMP.getMask());
        }
    }

    private String probe() {
        BeagleMtbd instance = null;
        try {
            instance = probeInstance();
            InstanceDetails details = instance.getDetails();
            if (gpuAsked && !BeagleFlag.PROCESSOR_GPU.isSet(details.getFlags())) {
                ResourceDetails resource = BeagleFactory.getResourceDetails(details.getResourceNumber());
                return "BEAGLE gave resource " + details.getResourceNumber()
                        + (resource != null ? " (" + resource.getName() + ")" : "") + ", not a GPU";
            }
            instance.allocateMtbdBuffers(4, Math.max(1, threadCount), 16, PROBE_NODES, 4,
                    MultiTypeBirthDeathFlowTable.DEFAULT_CELL_RATE_TIME,
                    MultiTypeBirthDeathFlowTable.DEFAULT_BLOCK_RATE_TIME, MultiTypeBirthDeathFlowTable.DEFAULT_ORDER,
                    MultiTypeBirthDeathFlowTable.DEFAULT_MAGNUS_ORDER,
                    plan(1, PROBE_NODES, MultiTypeBirthDeathFlowTable.DEFAULT_ORDER, 1));
            instance.setMtbdBuffer(BeagleMtbd.BUFFER_ARITHMETIC, new double[]{ARITHMETIC});
            return null;
        } catch (BeagleException e) {
            boolean missing = e.getErrCode() == BeagleErrorCode.NO_IMPLEMENTATION_ERROR.getErrCode();
            return e.getFunctionName() + " returned BEAGLE error " + e.getErrCode()
                    + (missing ? " (this BEAGLE build has no MTBD support on that resource)" : "");
        } catch (UnsatisfiedLinkError e) {
            return "the BEAGLE-BIT library has no MTBD natives (" + e.getMessage() + ")";
        } catch (LinkageError e) {
            return "the BEAGLE MTBD classes could not be linked (" + e + ")";
        } catch (RuntimeException e) {
            return e.getMessage() != null ? e.getMessage() : e.toString();
        } finally {
            finalizeQuietly(instance);
        }
    }

    private BeagleMtbd probeInstance() {
        int matrices = 2 * forwardMatrices(1, PROBE_NODES, MultiTypeBirthDeathFlowTable.DEFAULT_ORDER);
        return MtbdFactory.loadMtbdInstance(2 * 4, Math.max(2, typeCount), Math.max(PROBE_NODES, 6), matrices, 1,
                resourceList, preferenceFlags, requirementFlags);
    }

    private void preferCpu() {
        long threading = threadCount > 1 ? BeagleFlag.THREADING_OPENMP.getMask() : BeagleFlag.THREADING_NONE.getMask();
        preferenceFlags = (preferenceFlags & ~GPU_BITS & ~THREADING_BITS) | BeagleFlag.PROCESSOR_CPU.getMask()
                | threading;
        requirementFlags = (requirementFlags & ~GPU_BITS) | BeagleFlag.PROCESSOR_CPU.getMask();
        resourceList = new int[]{0};
        gpuAsked = false;
    }

    private void requireOpenMP() {
        String type = System.getProperty(THREADING_TYPE);
        if (type != null && !type.trim().equalsIgnoreCase("openmp")) return;
        BeagleMtbd instance = null;
        boolean openMP;
        try {
            instance = probeInstance();
            openMP = BeagleFlag.THREADING_OPENMP.isSet(instance.getDetails().getFlags());
        } catch (RuntimeException e) {
            openMP = true;
        } finally {
            finalizeQuietly(instance);
        }
        if (openMP) return;
        long preference = preferenceFlags, requirement = requirementFlags;
        preferenceFlags |= BeagleFlag.THREADING_OPENMP.getMask();
        requirementFlags |= BeagleFlag.THREADING_OPENMP.getMask();
        if (probe() != null) {
            preferenceFlags = preference;
            requirementFlags = requirement;
        }
    }

    private String describeRequest() {
        int threads = Math.max(1, threadCount);
        return (resourceList == null ? "any resource" : "resources " + Arrays.toString(resourceList))
                + ", preferred " + BeagleFlag.toString(preferenceFlags) + ", required "
                + BeagleFlag.toString(requirementFlags) + ", " + threads + " thread" + (threads > 1 ? "s" : "");
    }

    private static void logOnce(String line) {
        if (LOGGED.add(line)) LOGGER.warning(line);
    }

    private static void finalizeQuietly(BeagleMtbd instance) {
        if (instance == null) return;
        try {
            instance.finalize();
        } catch (Throwable ignored) {
        }
    }

    private boolean prepare(MultiTypeBirthDeathFlowTable table, double[][] treatment, int forward, int operations,
                            int trees) {
        if (beagle != null && builtTable == table && Arrays.deepEquals(builtTreatment, treatment)
                && forward <= forwardCapacity && operations <= operationCapacity && trees <= treeCapacity) {
            return true;
        }
        double bound = table.nodeBound();
        if (!MultiTypeBirthDeathFlowTable.withinTableBudget(bound, typeCount)) return false;
        int points = 1;
        for (int cells : table.getPieceCells()) points += cells;
        try {
            ensureCapacity(forward, operations, (int) Math.ceil(bound), points, Math.max(1, trees));
            if (builtTable == table && Arrays.deepEquals(builtTreatment, treatment)) return true;
            forgetBuiltState();
            generation++;
            uploadRates(table, treatment);
            int code = updateTable(table);
            if (code == BeagleErrorCode.OUT_OF_MEMORY_ERROR.getErrCode()) {
                double[] counts = new double[2];
                beagle.getMtbdBuffer(BeagleMtbd.BUFFER_TABLE_COUNTS, counts);
                recreate(forwardCapacity, operationCapacity, (int) Math.ceil(1.5 * counts[0]), pointCapacity,
                        treeCapacity);
                uploadRates(table, treatment);
                code = updateTable(table);
            }
            if (code == BeagleErrorCode.FLOATING_POINT_ERROR.getErrCode()
                    || code == BeagleErrorCode.OUT_OF_RANGE_ERROR.getErrCode()) {
                return false;
            }
            if (code != NO_ERROR) throw new IllegalStateException("updateMtbdTable returned BEAGLE error " + code);
        } catch (BeagleException e) {
            throw failure(e);
        }
        builtTable = table;
        builtTreatment = treatment;
        return true;
    }

    private void ensureCapacity(int forward, int operations, int tableNodes, int points, int trees) {
        if (beagle != null && forward <= forwardCapacity && operations <= operationCapacity
                && tableNodes <= tableNodeCapacity && points <= pointCapacity && trees <= treeCapacity) {
            return;
        }
        recreate(Math.max(forward, forwardCapacity), Math.max(operations, operationCapacity),
                Math.max(tableNodes, tableNodeCapacity), Math.max(points, pointCapacity),
                Math.max(trees, treeCapacity));
    }

    private void recreate(int forward, int operations, int tableNodes, int points, int trees) {
        release();
        forwardCapacity = grow(forwardCapacity, forward, 2, 4);
        operationCapacity = grow(operationCapacity, operations, 2, 4);
        tableNodeCapacity = grow(tableNodeCapacity, tableNodes, 4, 8);
        pointCapacity = grow(pointCapacity, points, 8, 4);
        treeCapacity = grow(treeCapacity, trees, 2, 1);
        int order = MultiTypeBirthDeathFlowTable.DEFAULT_ORDER;
        int matrices = forwardMatrices(epochCount, tableNodeCapacity, order);
        adjointBase = matrices;
        int eigen = Math.max(tableNodeCapacity, 4 * epochCount + 1 + treeCapacity);
        beagle = MtbdFactory.loadMtbdInstance(2 * forwardCapacity, typeCount, eigen, 2 * matrices, 1, resourceList,
                preferenceFlags, requirementFlags);
        generation++;
        beagle.allocateMtbdBuffers(forwardCapacity, Math.max(1, threadCount), pointCapacity, tableNodeCapacity,
                operationCapacity, MultiTypeBirthDeathFlowTable.DEFAULT_CELL_RATE_TIME,
                MultiTypeBirthDeathFlowTable.DEFAULT_BLOCK_RATE_TIME, order,
                MultiTypeBirthDeathFlowTable.DEFAULT_MAGNUS_ORDER,
                plan(epochCount, tableNodeCapacity, order, cladogenetic ? 0 : 1));
        beagle.setMtbdBuffer(BeagleMtbd.BUFFER_ARITHMETIC, new double[]{ARITHMETIC});
        if (!engineLogged) {
            logEngine();
            engineLogged = true;
        }
    }

    private void release() {
        finalizeQuietly(beagle);
        beagle = null;
        forgetBuiltState();
        priorsUploaded = new double[0][];
        generation++;
    }

    private void forgetBuiltState() {
        builtTable = null;
        builtTreatment = null;
        forwardMembers = null;
        forwardGeneration = -1;
    }

    private IllegalStateException failure(BeagleException e) {
        forgetBuiltState();
        return new IllegalStateException(e.getFunctionName() + " returned BEAGLE error " + e.getErrCode(), e);
    }

    private static int grow(int capacity, int need, int share, int extra) {
        return need <= capacity ? capacity : need + need / share + extra;
    }

    private void uploadRates(MultiTypeBirthDeathFlowTable table, double[][] treatment) {
        int d = typeCount, epochs = epochCount;
        double[] v = new double[d];
        double[] m = new double[d * d];
        for (int e = 0; e < epochs; e++) {
            for (int i = 0; i < d; i++) v[i] = table.getBirthRate(e, i);
            beagle.setStateFrequencies(4 * e, v);
            for (int i = 0; i < d; i++) v[i] = table.getDeathRate(e, i);
            beagle.setStateFrequencies(4 * e + 1, v);
            for (int i = 0; i < d; i++) v[i] = table.getSamplingRate(e, i);
            beagle.setStateFrequencies(4 * e + 2, v);
            for (int i = 0; i < d; i++) v[i] = treatment[e][i];
            beagle.setStateFrequencies(4 * e + 3, v);
            for (int i = 0; i < d; i++) {
                for (int j = 0; j < d; j++) m[i * d + j] = i == j ? 0.0 : table.getMigrationRate(e, i, j);
            }
            beagle.setTransitionMatrix(e, m, 0.0);
            if (cladogenetic) {
                for (int i = 0; i < d; i++) {
                    for (int j = 0; j < d; j++) m[i * d + j] = i == j ? 0.0 : table.getCrossBirthRate(e, i, j);
                }
                beagle.setTransitionMatrix(epochs + e, m, 0.0);
            }
        }
        for (int i = 0; i < d; i++) v[i] = table.getRhoSampling(i);
        beagle.setStateFrequencies(4 * epochs, v);
    }

    private int updateTable(MultiTypeBirthDeathFlowTable table) {
        double[] ages = MultiTypeBirthDeathFlowTable.pieceBounds(table.getChangeTimes(), table.getMaxAge());
        int pieces = ages.length - 1;
        int[] steps = table.getPieceCells();
        if (steps.length != pieces) {
            throw new IllegalArgumentException("the extinction grid needs step counts for " + pieces + " pieces");
        }
        int[] epochs = new int[pieces];
        int points = 1;
        for (int k = 0; k < pieces; k++) {
            epochs[k] = table.getEpochIndex(0.5 * (ages[k] + ages[k + 1]));
            points += steps[k];
        }
        int[] grid = {points, pieces, 1, points - 1 + pieces, 3};
        double[] changes = epochCount > 1 ? table.getChangeTimes() : null;
        try {
            beagle.updateMtbdTable(grid, ages, steps, epochs, changes, rateBuffers);
            return NO_ERROR;
        } catch (BeagleException e) {
            forgetBuiltState();
            return e.getErrCode();
        }
    }

    private void logEngine() {
        InstanceDetails details = beagle.getDetails();
        ResourceDetails resource = BeagleFactory.getResourceDetails(details.getResourceNumber());
        StringBuilder sb = new StringBuilder("  Using BEAGLE MTBD resource ");
        if (resource != null) {
            sb.append(resource.getNumber()).append(": ").append(resource.getName()).append("\n");
            if (resource.getDescription() != null) {
                for (String part : resource.getDescription().split("\\|")) {
                    if (part.trim().length() > 0) sb.append("    ").append(part.trim()).append("\n");
                }
            }
        } else {
            sb.append(details.getResourceNumber()).append(": ").append(details.getResourceName()).append("\n");
        }
        sb.append("    with instance flags: ").append(details).append(" and ").append(Math.max(1, threadCount))
                .append(" threads");
        LOGGER.info(sb.toString());
    }

    private static int levels(int order) {
        return order == 5 ? 3 : 2;
    }

    private static int forwardMatrices(int epochs, int tableNodes, int order) {
        return 2 * epochs + (4 + 2 * levels(order)) * tableNodes;
    }

    private static int[] plan(int epochs, int tableNodes, int order, int diagonalSlope) {
        int levels = levels(order);
        int base = 2 * epochs;
        return new int[]{levels, diagonalSlope, 0, base, base + 2 * tableNodes, base + 2 * tableNodes
                + levels * tableNodes, base + 2 * tableNodes + 2 * levels * tableNodes};
    }

    private void claimSlot(int nodeCount) {
        if (slotIndex >= 0 && n == nodeCount) return;
        if (slotIndex < 0) slotIndex = owner.slotCount++;
        slotBase = owner.slotEnd;
        n = nodeCount;
        stemRow = slotBase + 2 * n;
        owner.slotEnd = stemRow + 1 + n;
        half = new int[n];
        nodeRows = new int[n];
        kindOf = new byte[n];
        switched = new boolean[n];
        switchedList = new int[n];
        switchedCount = 0;
        storedNodeRows = new int[n];
        storedKindOf = new byte[n];
        tipMasks = new int[n];
        tipMasksGeneration = -1;
        Arrays.fill(nodeRows, Beagle.NONE);
        Arrays.fill(kindOf, (byte) -1);
        resident = false;
        stemValid = false;
        storedResident = false;
        halvesVersion++;
    }

    private int rowOf(int node) {
        return slotBase + half[node] * n + node;
    }

    private void switchNode(int node) {
        if (!storePending || switched[node]) return;
        switched[node] = true;
        switchedList[switchedCount++] = node;
        storedNodeRows[node] = nodeRows[node];
        storedKindOf[node] = kindOf[node];
        half[node] ^= 1;
        if (nodeRows[node] != Beagle.NONE) nodeRows[node] = rowOf(node);
        halvesVersion++;
    }

    private void switchAll() {
        for (int node = 0; node < n; node++) switchNode(node);
    }

    /**
     * Moves to the spare row only the nodes this pass will write. switchNode keeps the old row
     * for restoreState, and a node that is not written keeps both its row and its density, which
     * is what makes a partial operation list worth sending.
     */
    private void switchWritten() {
        if (!opsFiltered) {
            switchAll();
            return;
        }
        int count = recordInts[OPERATIONS];
        for (int k = 0; k < count; k++) switchNode(recordInts[HEADER + k * OP_INTS]);
    }

    private void clearSwitched() {
        for (int k = 0; k < switchedCount; k++) switched[switchedList[k]] = false;
        switchedCount = 0;
    }

    private void markResident(Tree tree, int[] tipTypes) {
        if (!opsFiltered) {
            Arrays.fill(nodeRows, Beagle.NONE);
            Arrays.fill(kindOf, (byte) -1);
        }
        int count = recordInts[OPERATIONS];
        for (int k = 0; k < count; k++) {
            int at = HEADER + k * OP_INTS;
            int node = recordInts[at];
            nodeRows[node] = rowOf(node);
            kindOf[node] = (byte) recordInts[at + 1];
        }
        resident = true;
        stemValid = true;
        residentGeneration = owner.generation;
        residentTree = tree;
        residentTips = tipTypes;
        residentOrigin = getOriginAge();
        residentOffset = getOffset();
        residentTable = getRateTable();
        residentTreatment = getTreatment();
    }

    private void uploadPrior(BeagleMultiTypeBirthDeathLikelihood member) {
        int index = member.slotIndex;
        if (priorsUploaded.length <= index) priorsUploaded = Arrays.copyOf(priorsUploaded, index + 1);
        double[] prior = member.getRootPrior();
        if (!Arrays.equals(prior, priorsUploaded[index])) {
            beagle.setStateFrequencies(4 * epochCount + 1 + index, prior);
            priorsUploaded[index] = prior.clone();
        }
    }

    private void uploadAllowedRow(BeagleMultiTypeBirthDeathLikelihood member, int node, int mask) {
        if (member.tipMasksGeneration != generation) {
            Arrays.fill(member.tipMasks, 0);
            member.tipMasksGeneration = generation;
        }
        if (member.tipMasks[node] == mask) return;
        double[] row = new double[typeCount];
        for (int i = 0; i < typeCount && i < 32; i++) row[i] = ((mask >>> i) & 1) != 0 ? 1.0 : 0.0;
        beagle.setPartials(member.stemRow + 1 + node, row);
        member.tipMasks[node] = mask;
    }

    private void records(Tree tree, int[] tipTypes, boolean full) {
        if (tree != listenedTree) {
            if (listenedTree != null) listenedTree.removeModelListener(treeListener);
            listenedTree = null;
            if (tree instanceof Model) {
                listenedTree = (Model) tree;
                listenedTree.addModelListener(treeListener);
            }
            recordsDirty = true;
        }
        MultiTypeBirthDeathFlowTable table = getRateTable();
        int types = table.getTypeCount();
        boolean[] rho = new boolean[types];
        for (int i = 0; i < types; i++) rho[i] = table.getRhoSampling(i) > 0.0;
        double[] changeTimes = table.getChangeTimes();
        if (!recordsDirty && listenedTree != null && recordInts != null && recordTree == tree
                && recordTips == tipTypes && recordAges[ORIGIN_AGE] == getOriginAge()
                && recordInts[TOP_TERM] == topTerm() && recordAges[OFFSET] == getOffset()
                && Arrays.equals(recordChangeTimes, changeTimes) && Arrays.equals(recordRho, rho)
                && !(full && opsFiltered)) {
            return;
        }

        traverse(tree, tipTypes);
        double rootAge = getRootAge();
        double tolerance = heightTolerance(rootAge);
        // Send only the nodes whose density has to be recomputed. The engine keeps one density
        // row per node between calls, and updateMtbdPartialsIncremental rebuilds the tree's log
        // scale sum from the row map rather than from this pass's operations, so a node left out
        // still contributes the value it already holds. The root always goes in: the engine
        // requires its row to appear in the map, and the tree-level result reads it.
        boolean filtered = !full && !isAllDirty() && rowsValid && recordGeneration == owner.generation;
        int rootNode = getRootNodeNumber();
        int count = 0;
        for (int k = 0; k < operationCount; k++) {
            int node = postorder[k];
            if (!filtered || nodeDirty[node] || node == rootNode) count++;
        }
        opsFiltered = filtered;
        // Which node numbers the post-order actually visits. A sampled ancestor's tip drops out
        // of it, so its row is never computed and must be marked absent in the row map rather
        // than pointed at an uninitialised row.
        byte[] active = new byte[tree.getNodeCount()];
        for (int k = 0; k < operationCount; k++) active[postorder[k]] = 1;
        recordActive = active;
        int[] ints = new int[HEADER + count * OP_INTS];
        double[] ages = new double[HEADER + count * OP_AGES];
        int slot = 0;
        for (int k = 0; k < operationCount; k++) {
            int node = postorder[k];
            if (filtered && !nodeDirty[node] && node != rootNode) continue;
            int at = HEADER + slot * OP_INTS;
            int code = type[node];
            int beagleKind = nodeKind(kind[node], age[node], code, tolerance);
            if (beagleKind == BeagleMtbd.NODE_BIRTH && childCount[node] != 2) {
                throw new IllegalArgumentException("the native MTBD engine needs a binary tree; node " + node
                        + " has " + childCount[node] + " children");
            }
            ints[at] = node;
            ints[at + 1] = beagleKind;
            ints[at + 2] = Beagle.NONE;
            if (beagleKind != BeagleMtbd.NODE_BIRTH) {
                if (code >= 0) {
                    ints[at + 2] = code;
                } else {
                    ints[at + 3] = allowedTypes(code);
                }
            }
            ints[at + 4] = epoch[node];
            ints[at + 5] = childCount[node] > 0 ? child[node][0] : Beagle.NONE;
            ints[at + 6] = childCount[node] > 1 ? child[node][1] : Beagle.NONE;
            int a = HEADER + slot * OP_AGES;
            ages[a] = age[node];
            if (childCount[node] > 0) ages[a + 1] = childAge[node][0];
            if (childCount[node] > 1) ages[a + 2] = childAge[node][1];
            slot++;
        }
        ints[OPERATIONS] = count;
        ints[LEAVES] = getLeafCount();
        ints[SAMPLED_ANCESTORS] = getSampledAncestorCount();
        ints[ROOT_NODE] = getRootNodeNumber();
        ints[ORDERED] = isOrdered() ? 1 : 0;
        ints[TOP_TERM] = topTerm();
        ages[ROOT_AGE] = rootAge;
        ages[ORIGIN_AGE] = getOriginAge();
        ages[OFFSET] = getOffset();
        ages[TOLERANCE] = tolerance;
        recordGeneration = owner.generation;
        recordInts = ints;
        recordAges = ages;
        scanGaps(tree, tolerance);
        recordTree = tree;
        recordTips = tipTypes;
        recordChangeTimes = changeTimes;
        recordRho = rho;
        recordsDirty = false;
    }

    private void scanGaps(Tree tree, double tolerance) {
        double maxAncestorGap = 0.0, minSeparateGap = Double.POSITIVE_INFINITY;
        for (int i = 0; i < tree.getInternalNodeCount(); i++) {
            NodeRef node = tree.getInternalNode(i);
            if (tree.getChildCount(node) != 2) continue;
            double height = tree.getNodeHeight(node);
            NodeRef ancestor = findSampledAncestorChild(tree, node, height, tolerance);
            for (int c = 0; c < 2; c++) {
                NodeRef below = tree.getChild(node, c);
                if (!tree.isExternal(below)) continue;
                double gap = Math.abs(tree.getNodeHeight(below) - height);
                if (ancestor != null && below.getNumber() == ancestor.getNumber()) {
                    maxAncestorGap = Math.max(maxAncestorGap, gap);
                } else {
                    minSeparateGap = Math.min(minSeparateGap, gap);
                }
            }
        }
        recordAges[MAX_ANCESTOR_GAP] = maxAncestorGap;
        recordAges[MIN_SEPARATE_GAP] = minSeparateGap;
    }

    private boolean feasible() {
        if (recordInts[ORDERED] == 0) return false;
        double rootAge = recordAges[ROOT_AGE], originAge = recordAges[ORIGIN_AGE];
        if (originAge > 0.0 && originAge < rootAge) return false;
        double maxAge = getRateTable().getMaxAge();
        return Math.max(maxAge, Math.max(rootAge, originAge)) <= maxAge;
    }

    private int topTerm() {
        return hasOrigin() && !conditionsOnSurvival() ? BeagleMtbd.TOP_UNCONDITIONED : BeagleMtbd.TOP_AUTO;
    }

    private int nodeKind(int operationKind, double nodeAge, int code, double tolerance) {
        if (operationKind == TIP) {
            return isPresentDaySampleAt(nodeAge, code, tolerance) ? BeagleMtbd.NODE_TIP_PRESENT : BeagleMtbd.NODE_TIP;
        }
        return operationKind == SAMPLED_ANCESTOR ? BeagleMtbd.NODE_SAMPLED_ANCESTOR : BeagleMtbd.NODE_BIRTH;
    }

    private void segment() {
        if (segmentSource == recordInts && segmentHalves == halvesVersion && segmentBase == slotBase) return;
        int count = recordInts[OPERATIONS];
        int[] ops = new int[count * BeagleMtbd.OP_COUNT];
        double[] opAges = new double[count * BeagleMtbd.OP_AGE_COUNT];
        int[] ambiguous = new int[2 * count];
        int ambiguousCount = 0;
        for (int k = 0; k < count; k++) {
            int at = HEADER + k * OP_INTS;
            int a = HEADER + k * OP_AGES;
            int node = recordInts[at];
            int mask = recordInts[at + 3];
            int first = recordInts[at + 5], second = recordInts[at + 6];
            int tipRow = Beagle.NONE;
            if (mask != 0) {
                tipRow = stemRow + 1 + node;
                ambiguous[2 * ambiguousCount] = node;
                ambiguous[2 * ambiguousCount + 1] = mask;
                ambiguousCount++;
            }
            writeOperation(ops, opAges, k, rowOf(node), first >= 0 ? rowOf(first) : Beagle.NONE,
                    second >= 0 ? rowOf(second) : Beagle.NONE, recordInts[at + 1], recordInts[at + 2], tipRow,
                    recordInts[at + 4], node, recordAges[a], recordAges[a + 1], recordAges[a + 2]);
        }
        int[] tree = new int[BeagleMtbd.TREE_OP_COUNT];
        double[] treeAges = new double[BeagleMtbd.TREE_AGE_COUNT];
        double originAge = recordAges[ORIGIN_AGE];
        writeTree(tree, treeAges, 0, rowOf(recordInts[ROOT_NODE]), originAge > 0.0 ? stemRow : Beagle.NONE,
                recordInts[TOP_TERM], 4 * epochCount + 1 + slotIndex, recordInts[LEAVES],
                recordInts[SAMPLED_ANCESTORS], 0, count, n, recordAges[ROOT_AGE], originAge);
        int[] rows = new int[n];
        byte[] active = recordActive;
        for (int node = 0; node < n; node++) {
            rows[node] = active != null && node < active.length && active[node] != 0 ? rowOf(node) : -1;
        }
        segmentNodeRows = rows;
        segmentOps = ops;
        segmentOpAges = opAges;
        segmentTree = tree;
        segmentTreeAges = treeAges;
        segmentAmbiguous = ambiguous;
        segmentAmbiguousCount = ambiguousCount;
        segmentSource = recordInts;
        segmentHalves = halvesVersion;
        segmentBase = slotBase;
        segmentStamp++;
    }

    private static void writeOperation(int[] ops, double[] ages, int k, int row, int firstChild, int secondChild,
                                       int kind, int type, int tipRow, int epoch, int node, double age,
                                       double firstChildAge, double secondChildAge) {
        int o = k * BeagleMtbd.OP_COUNT;
        ops[o] = row;
        ops[o + 1] = firstChild;
        ops[o + 2] = secondChild;
        ops[o + 3] = Beagle.NONE;
        ops[o + 4] = Beagle.NONE;
        ops[o + 5] = kind;
        ops[o + 6] = type;
        ops[o + 7] = tipRow;
        ops[o + 8] = Beagle.NONE;
        ops[o + 9] = epoch;
        ops[o + 10] = node;
        int a = k * BeagleMtbd.OP_AGE_COUNT;
        ages[a] = age;
        ages[a + 1] = firstChildAge;
        ages[a + 2] = secondChildAge;
    }

    private static void writeTree(int[] records, double[] ages, int t, int rootRow, int stem, int topTerm,
                                  int priorIndex, int tips, int sampledAncestors, int first, int count, int nodes,
                                  double rootAge, double originAge) {
        int at = t * BeagleMtbd.TREE_OP_COUNT;
        records[at] = rootRow;
        records[at + 1] = stem;
        records[at + 2] = topTerm;
        records[at + 3] = priorIndex;
        records[at + 4] = tips;
        records[at + 5] = sampledAncestors;
        records[at + 6] = first;
        records[at + 7] = count;
        records[at + 8] = nodes;
        ages[t * BeagleMtbd.TREE_AGE_COUNT] = rootAge;
        ages[t * BeagleMtbd.TREE_AGE_COUNT + 1] = originAge;
    }

    @Override
    protected void setRates(MultiTypeBirthDeathFlowTable table, double[][] treatment, double finalSampleOffset,
                            int nodeCount) {
        setRateState(table, treatment, finalSampleOffset);
    }

    @Override
    double calculateLogLikelihood(Tree tree, int[] tipTypes) {
        lastTree = tree;
        lastTips = tipTypes;
        return corrected(nativeLogLikelihood(tree, tipTypes));
    }

    @Override
    double[] calculateGradient(Tree tree, int[] tipTypes) {
        // Cleared first, not after the switch: everything below can abort, and a half-done
        // wholesale switch leaves rows that no later partial pass may trust.
        rowsValid = false;
        records(tree, tipTypes, true);
        if (!feasible()) throw new ArithmeticException("log likelihood is not finite");
        BeagleMultiTypeBirthDeathLikelihood[] members = {this};
        double[][] gradients;
        synchronized (owner) {
            claimSlot(tree.getNodeCount());
            if (storePending) switchAll();
            segment();
            if (!owner.prepare(getRateTable(), getTreatment(), owner.slotEnd, recordInts[OPERATIONS],
                    owner.slotCount)) {
                throw new ArithmeticException("log likelihood is not finite");
            }
            double logL = owner.forwardIfNeeded(members)[0];
            markResident(tree, tipTypes);
            keepLogLikelihood(logL);
            double value = corrected(logL);
            if (Double.isNaN(value) || Double.isInfinite(value)) {
                throw new ArithmeticException("log likelihood is not finite");
            }
            gradients = owner.reverse(members, needsSweep());
        }
        return Arrays.copyOf(gradients[0], MultiTypeBirthDeathSerialSamplingModel.gradientDimension(typeCount,
                epochCount, cladogenetic));
    }

    @Override
    double[][] forestGradient(MultiTypeBirthDeathLikelihood[] cores, Tree[] trees, int[][] tipTypes) {
        int count = cores.length;
        if (count == 0) return new double[0][];
        if (cores[0] != this) throw new IllegalStateException("a forest gradient runs on its first tree's core");
        BeagleMultiTypeBirthDeathLikelihood[] members = new BeagleMultiTypeBirthDeathLikelihood[count];
        for (int i = 0; i < count; i++) {
            if (!(cores[i] instanceof BeagleMultiTypeBirthDeathLikelihood)
                    || ((BeagleMultiTypeBirthDeathLikelihood) cores[i]).owner != owner) {
                throw new IllegalArgumentException("every tree of a native MTBD forest needs a BEAGLE core of the "
                        + "same model");
            }
            members[i] = (BeagleMultiTypeBirthDeathLikelihood) cores[i];
        }
        double[][] out = new double[count][];
        boolean[] done = new boolean[count];
        int[] picked = new int[count];
        for (int lead = 0; lead < count; lead++) {
            if (done[lead]) continue;
            int size = 0;
            for (int j = lead; j < count; j++) {
                if (done[j] || members[j].getRateTable() != members[lead].getRateTable()
                        || !Arrays.deepEquals(members[j].getTreatment(), members[lead].getTreatment())) {
                    continue;
                }
                done[j] = true;
                picked[size++] = j;
            }
            BeagleMultiTypeBirthDeathLikelihood[] group = new BeagleMultiTypeBirthDeathLikelihood[size];
            Tree[] groupTrees = new Tree[size];
            int[][] groupTips = new int[size][];
            for (int k = 0; k < size; k++) {
                group[k] = members[picked[k]];
                groupTrees[k] = trees[picked[k]];
                groupTips[k] = tipTypes[picked[k]];
            }
            double[][] gradients = owner.runGroup(group, groupTrees, groupTips);
            for (int k = 0; k < size; k++) out[picked[k]] = gradients[k];
        }
        return out;
    }

    private double[][] runGroup(BeagleMultiTypeBirthDeathLikelihood[] members, Tree[] trees, int[][] tips) {
        int size = members.length;
        for (int k = 0; k < size; k++) {
            members[k].rowsValid = false;
            members[k].records(trees[k], tips[k], true);
        }
        boolean sweeps = groups(members).length > 0;
        for (int k = 0; k < size; k++) {
            if (!members[k].feasible()) throw new ArithmeticException("log likelihood is not finite");
        }
        double[][] gradients;
        synchronized (this) {
            for (int k = 0; k < size; k++) {
                members[k].claimSlot(trees[k].getNodeCount());
                if (members[k].storePending) members[k].switchAll();
            }
            int operations = 0;
            for (BeagleMultiTypeBirthDeathLikelihood member : members) {
                member.segment();
                operations += member.recordInts[OPERATIONS];
            }
            if (size > 1) {
                if (forestOps.length < operations * BeagleMtbd.OP_COUNT) {
                    forestOps = new int[operations * BeagleMtbd.OP_COUNT];
                    forestOpAges = new double[operations * BeagleMtbd.OP_AGE_COUNT];
                }
                if (forestTrees.length < size * BeagleMtbd.TREE_OP_COUNT) {
                    forestTrees = new int[size * BeagleMtbd.TREE_OP_COUNT];
                    forestTreeAges = new double[size * BeagleMtbd.TREE_AGE_COUNT];
                }
                int first = 0;
                for (int k = 0; k < size; k++) {
                    BeagleMultiTypeBirthDeathLikelihood member = members[k];
                    int count = member.recordInts[OPERATIONS];
                    System.arraycopy(member.segmentOps, 0, forestOps, first * BeagleMtbd.OP_COUNT,
                            count * BeagleMtbd.OP_COUNT);
                    System.arraycopy(member.segmentOpAges, 0, forestOpAges, first * BeagleMtbd.OP_AGE_COUNT,
                            count * BeagleMtbd.OP_AGE_COUNT);
                    System.arraycopy(member.segmentTree, 0, forestTrees, k * BeagleMtbd.TREE_OP_COUNT,
                            BeagleMtbd.TREE_OP_COUNT);
                    System.arraycopy(member.segmentTreeAges, 0, forestTreeAges, k * BeagleMtbd.TREE_AGE_COUNT,
                            BeagleMtbd.TREE_AGE_COUNT);
                    forestTrees[k * BeagleMtbd.TREE_OP_COUNT + 6] = first;
                    first += count;
                }
            }
            if (!prepare(members[0].getRateTable(), members[0].getTreatment(), slotEnd, operations, slotCount)) {
                throw new ArithmeticException("log likelihood is not finite");
            }
            double[] logL = forwardIfNeeded(members);
            double[] values = new double[size];
            for (int k = 0; k < size; k++) {
                members[k].markResident(trees[k], tips[k]);
                values[k] = members[k].corrected(logL[k]);
                members[k].keepLogLikelihood(logL[k]);
            }
            for (double value : values) {
                if (Double.isNaN(value) || Double.isInfinite(value)) {
                    throw new ArithmeticException("log likelihood is not finite");
                }
            }
            gradients = reverse(members, sweeps);
        }
        int dimension = MultiTypeBirthDeathSerialSamplingModel.gradientDimension(typeCount, epochCount, cladogenetic);
        for (int k = 0; k < size; k++) gradients[k] = Arrays.copyOf(gradients[k], dimension);
        return gradients;
    }

    private double nativeLogLikelihood(Tree tree, int[] tipTypes) {
        records(tree, tipTypes, false);
        if (!feasible()) return Double.NEGATIVE_INFINITY;
        synchronized (owner) {
            claimSlot(tree.getNodeCount());
            if (storePending) switchWritten();
            segment();
            if (!owner.prepare(getRateTable(), getTreatment(), owner.slotEnd, recordInts[OPERATIONS],
                    owner.slotCount)) {
                return Double.NEGATIVE_INFINITY;
            }
            if (opsFiltered && recordGeneration != owner.generation) {
                // Rebuilding the flow table drops every density the engine was holding, so the
                // nodes this pass meant to reuse are gone. Build the list again, in full.
                recordsDirty = true;
                records(tree, tipTypes, true);
                if (storePending) switchWritten();
                segment();
                if (!owner.prepare(getRateTable(), getTreatment(), owner.slotEnd, recordInts[OPERATIONS],
                        owner.slotCount)) {
                    return Double.NEGATIVE_INFINITY;
                }
            }
            // Always the incremental call, even when the list is full: only updateMtbdOperation
            // marks a row as holding a computed density, and a later partial pass needs every
            // untouched row to carry that mark.
            double logL = owner.forward(new BeagleMultiTypeBirthDeathLikelihood[]{this}, true)[0];
            rowsValid = true;
            markResident(tree, tipTypes);
            keepLogLikelihood(logL);
            // Every dirty node has now been recomputed natively. The early returns above leave the
            // invalidation standing on purpose: they compute nothing.
            densitiesRefreshed();
            return logL;
        }
    }

    private double[] forward(BeagleMultiTypeBirthDeathLikelihood[] members) {
        return forward(members, false);
    }

    private double[] forward(BeagleMultiTypeBirthDeathLikelihood[] members, boolean incremental) {
        int count = members.length;
        BeagleMultiTypeBirthDeathLikelihood lead = members[0];
        boolean forest = count > 1;
        int[] ops = forest ? forestOps : lead.segmentOps;
        double[] opAges = forest ? forestOpAges : lead.segmentOpAges;
        int[] trees = forest ? forestTrees : lead.segmentTree;
        double[] treeAges = forest ? forestTreeAges : lead.segmentTreeAges;
        int operations = 0;
        for (BeagleMultiTypeBirthDeathLikelihood member : members) operations += member.recordInts[OPERATIONS];
        try {
            for (BeagleMultiTypeBirthDeathLikelihood member : members) uploadPrior(member);
            for (BeagleMultiTypeBirthDeathLikelihood member : members) {
                for (int r = 0; r < member.segmentAmbiguousCount; r++) {
                    uploadAllowedRow(member, member.segmentAmbiguous[2 * r], member.segmentAmbiguous[2 * r + 1]);
                }
            }
            forwardMembers = null;
            if (incremental) {
                int[] nodeRows;
                if (count == 1) {
                    nodeRows = lead.segmentNodeRows;
                } else {
                    int rows = 0;
                    for (BeagleMultiTypeBirthDeathLikelihood member : members) rows += member.n;
                    nodeRows = new int[rows];
                    int at = 0;
                    for (BeagleMultiTypeBirthDeathLikelihood member : members) {
                        System.arraycopy(member.segmentNodeRows, 0, nodeRows, at, member.n);
                        at += member.n;
                    }
                }
                double[] incrementalLogL = new double[count];
                beagle.updateMtbdPartialsIncremental(ops, operations, opAges, trees, count, treeAges, nodeRows,
                        rateBuffers, incrementalLogL);
                // Deliberately not cached as a forward pass: the incremental call leaves no state
                // for a reverse sweep, so a later gradient has to run the full pass itself.
                return incrementalLogL;
            }
            beagle.updateMtbdPartials(ops, operations, opAges, rateBuffers);
            double[] logL = new double[count];
            beagle.accumulateMtbdPartials(ops, operations, trees, count, treeAges, rateBuffers, logL);
            long[] stamps = new long[count];
            for (int t = 0; t < count; t++) stamps[t] = members[t].segmentStamp;
            forwardMembers = members.clone();
            forwardStamps = stamps;
            forwardGeneration = generation;
            forwardLogL = logL.clone();
            return logL;
        } catch (BeagleException e) {
            throw failure(e);
        }
    }

    private double[] forwardIfNeeded(BeagleMultiTypeBirthDeathLikelihood[] members) {
        boolean same = forwardMembers != null && forwardGeneration == generation
                && forwardMembers.length == members.length;
        for (int t = 0; same && t < members.length; t++) {
            BeagleMultiTypeBirthDeathLikelihood member = members[t];
            same = forwardMembers[t] == member && forwardStamps[t] == member.segmentStamp
                    && member.slotIndex < priorsUploaded.length
                    && Arrays.equals(member.getRootPrior(), priorsUploaded[member.slotIndex]);
        }
        return same ? forwardLogL.clone() : forward(members);
    }

    private double[][] reverse(BeagleMultiTypeBirthDeathLikelihood[] members, boolean sweeps) {
        int count = members.length;
        BeagleMultiTypeBirthDeathLikelihood lead = members[0];
        boolean forest = count > 1;
        int[] ops = forest ? forestOps : lead.segmentOps;
        double[] opAges = forest ? forestOpAges : lead.segmentOpAges;
        int[] trees = forest ? forestTrees : lead.segmentTree;
        double[] treeAges = forest ? forestTreeAges : lead.segmentTreeAges;
        int operations = 0;
        for (BeagleMultiTypeBirthDeathLikelihood member : members) operations += member.recordInts[OPERATIONS];
        int length = packedLength(typeCount, epochCount, cladogenetic);
        double[][] gradients = new double[count][];
        try {
            MultiTypeBirthDeathLikelihood[][] groups = null;
            double[][][] densities = null;
            int points = 1, slopeRows = 0;
            if (sweeps) {
                int[] cells = builtTable.getPieceCells();
                for (int c : cells) points += c;
                slopeRows = points - 1 + cells.length;
                int[][] indices = groups(members);
                groups = new MultiTypeBirthDeathLikelihood[indices.length][];
                densities = new double[indices.length][][];
                for (int g = 0; g < indices.length; g++) {
                    int[] group = indices[g];
                    MultiTypeBirthDeathFlowTable table = members[group[0]].getRateTable();
                    if (table.getGridSize() + 1 != points || table.getSlopeRowCount() != slopeRows) {
                        throw new IllegalStateException("the root term's E grid (" + (table.getGridSize() + 1)
                                + " points) is not the native one (" + points + " points)");
                    }
                    groups[g] = new MultiTypeBirthDeathLikelihood[group.length];
                    densities[g] = new double[group.length][];
                    for (int k = 0; k < group.length; k++) {
                        BeagleMultiTypeBirthDeathLikelihood member = members[group[k]];
                        groups[g][k] = member;
                        densities[g][k] = new double[typeCount];
                        beagle.getPartials(member.rowOf(member.recordInts[ROOT_NODE]), Beagle.NONE, densities[g][k]);
                    }
                }
            }
            double[] flat = new double[count * length];
            beagle.accumulateMtbdPartialsGrad(ops, operations, trees, count, treeAges, rateBuffers, forwardCapacity,
                    adjointBase, flat);
            for (int t = 0; t < count; t++) gradients[t] = Arrays.copyOfRange(flat, t * length, (t + 1) * length);
            beagle.updateMtbdFlowCellsGrad(rateBuffers, adjointBase, gradients[0]);
            if (sweeps) {
                for (MultiTypeBirthDeathLikelihood sums : sweep(groups, densities)) {
                    if (sums.isEmpty()) continue;
                    addNativeSources(BeagleMtbd.BUFFER_EXTINCTION_POINT_SOURCES, sums.pointSources(), points);
                    addNativeSources(BeagleMtbd.BUFFER_EXTINCTION_SLOPE_SOURCES, sums.slopeSources(), slopeRows);
                    double[] rates = sums.rateGradient();
                    for (int i = 0; i < rates.length; i++) gradients[0][i] += rates[i];
                }
            }
            beagle.updateMtbdExtinctionGrad(rateBuffers, gradients[0]);
        } catch (BeagleException e) {
            forgetBuiltState();
            if (e.getErrCode() == BeagleErrorCode.FLOATING_POINT_ERROR.getErrCode()) {
                throw new ArithmeticException("log likelihood is not finite");
            }
            throw new IllegalStateException(e.getFunctionName() + " returned BEAGLE error " + e.getErrCode(), e);
        }
        return gradients;
    }

    private void addNativeSources(int buffer, double[][] rows, int expectedRows) {
        if (rows == null) return;
        if (rows.length != expectedRows) {
            throw new IllegalStateException("a source table of " + rows.length + " rows for a native table of "
                    + expectedRows);
        }
        boolean point = buffer == BeagleMtbd.BUFFER_EXTINCTION_POINT_SOURCES;
        int size = expectedRows * typeCount;
        double[] flat = point ? pointSourceCopy : slopeSourceCopy;
        if (flat == null || flat.length != size) {
            flat = new double[size];
            if (point) pointSourceCopy = flat; else slopeSourceCopy = flat;
        }
        beagle.getMtbdBuffer(buffer, flat);
        for (int r = 0; r < expectedRows; r++) {
            double[] row = rows[r];
            for (int k = 0; k < typeCount; k++) flat[r * typeCount + k] += row[k];
        }
        beagle.setMtbdBuffer(buffer, flat);
    }

    private static int packedLength(int d, int epochs, boolean cladogenetic) {
        return MultiTypeBirthDeathSerialSamplingModel.gradientDimension(d, epochs, cladogenetic) + (epochs + 2) * d
                + epochs - 1;
    }

    private void keepLogLikelihood(double logL) {
        residentLogL = logL;
        double[] prior = getRootPrior();
        if (residentPrior == null || !Arrays.equals(prior, residentPrior)) residentPrior = prior.clone();
    }

    private double corrected(double value) {
        if (getRootKind() != MultiTypeBirthDeathSerialSamplingModel.RootKind.CLUSTER || Double.isNaN(value)
                || Double.isInfinite(value)) {
            return value;
        }
        return value + clusterCorrection();
    }

    private double clusterCorrection() {
        double[] prior = getRootPrior();
        double[] normaliser = new double[prior.length];
        normaliser(getRateTable(), getRootTermAge(), normaliser);
        return Math.log(dot(prior, normaliser)) - Math.log(getClusterConditioning());
    }

    private static void addLogNormaliserAdjoint(MultiTypeBirthDeathLikelihood term,
                                                MultiTypeBirthDeathLikelihood sums) {
        MultiTypeBirthDeathFlowTable table = term.getRateTable();
        double rootAge = term.getRootTermAge();
        double[] prior = term.getRootPrior();
        int d = table.getTypeCount();
        double[] e = new double[d];
        double normaliser = weightedNormaliser(table, rootAge, prior, e);
        int epoch = table.getEpochIndex(rootAge);
        double[] birth = new double[d];
        double[] cross = table.isCladogenetic() ? new double[d * d] : null;
        double[] extinction = new double[d];
        minusLogNormaliserAdjoint(table, epoch, e, prior, normaliser, birth, cross, extinction);
        double[] source = new double[d];
        for (int i = 0; i < d; i++) {
            sums.addRate(sums.birthIndex(epoch, i), -birth[i]);
            if (cross != null) {
                for (int j = 0; j < d; j++) {
                    if (i != j) sums.addRate(sums.crossIndex(epoch, i, j), -cross[i * d + j]);
                }
            }
            source[i] = -extinction[i];
        }
        sums.addExtinctionAtAge(rootAge, source);
    }

    private static MultiTypeBirthDeathLikelihood[] sweep(MultiTypeBirthDeathLikelihood[][] groups,
                                                             double[][][] densities) {
        MultiTypeBirthDeathLikelihood[] out = new MultiTypeBirthDeathLikelihood[groups.length];
        for (int g = 0; g < groups.length; g++) {
            MultiTypeBirthDeathLikelihood[] group = groups[g];
            MultiTypeBirthDeathLikelihood sums = new MultiTypeBirthDeathLikelihood(group[0].getRateTable(),
                    0.0);
            sweepRootTerms(group, densities[g], sums);
            if (group[0].getRootKind() == MultiTypeBirthDeathSerialSamplingModel.RootKind.CLUSTER) {
                for (MultiTypeBirthDeathLikelihood term : group) addLogNormaliserAdjoint(term, sums);
            }
            out[g] = sums;
        }
        return out;
    }

    @Override
    double originDerivative() {
        if (!hasOrigin()) throw new IllegalStateException("the root term has no origin");
        boolean current;
        synchronized (owner) {
            current = stemValid && resident && lastTree != null && residentTree == lastTree
                    && residentGeneration == owner.generation && residentTips == lastTips
                    && residentOrigin == getOriginAge() && residentTable == getRateTable()
                    && Arrays.deepEquals(residentTreatment, getTreatment())
                    && Arrays.equals(residentPrior, getRootPrior());
        }
        if (!current) {
            if (lastTree == null) throw new IllegalStateException("the stem was not lifted to the origin");
            double logL = nativeLogLikelihood(lastTree, lastTips);
            if (!(logL > Double.NEGATIVE_INFINITY)) throw new ArithmeticException("log likelihood is not finite");
            if (!stemValid) throw new IllegalStateException("the stem was not lifted to the origin");
        }
        double[] top = new double[typeCount];
        synchronized (owner) {
            try {
                owner.beagle.getPartials(stemRow, Beagle.NONE, top);
            } catch (BeagleException e) {
                throw owner.failure(e);
            }
        }
        return stemDerivative(getRateTable(), top);
    }

    @Override
    double[][] countEvents(Tree tree, int[] tipTypes) {
        return javaCore().countEvents(tree, tipTypes);
    }

    @Override
    double[] calculateNodeAgeGradient(Tree tree, int[] tipTypes) {
        return javaCore().calculateNodeAgeGradient(tree, tipTypes);
    }

    @Override
    MultiTypeBirthDeathLikelihood javaCore() {
        synchronized (plainCoreLock) {
            if (plainCore == null) {
                plainCore = new MultiTypeBirthDeathLikelihood(typeCount, epochCount, cladogenetic);
            }
            if (plainCore.getRateGeneration() != getRateGeneration() || plainCore.getRateTable() != getRateTable()) {
                plainCore.setRates(getRateTable(), getTreatment(), getOffset(), 0);
                plainCore.setRateGeneration(getRateGeneration());
            }
            MultiTypeBirthDeathSerialSamplingModel.RootKind kind = getRootKind();
            if (kind == MultiTypeBirthDeathSerialSamplingModel.RootKind.ORIGIN) {
                plainCore.setOriginTerm(getRootPrior(), getRootTermAge(), getOriginAge(), conditionsOnSurvival());
            } else if (kind == MultiTypeBirthDeathSerialSamplingModel.RootKind.ROOT) {
                plainCore.setRootConditioning(getRootPrior(), getRootTermAge());
            } else {
                throw new IllegalStateException("event counts, type histories and node-age gradients take the root "
                        + "prior alone");
            }
            return plainCore;
        }
    }

    @Override
    void storeState() {
        super.storeState();
        storedRecordInts = recordsDirty ? null : recordInts;
        storedRecordAges = recordAges;
        storedRecordTree = recordTree;
        storedRecordTips = recordTips;
        storedRecordChangeTimes = recordChangeTimes;
        storedRecordRho = recordRho;
        storedOpsFiltered = opsFiltered;
        storedRecordActive = recordActive;
        storedRecordGeneration = recordGeneration;
        storedRowsValid = rowsValid;
        treeChangedSinceStore = false;
        synchronized (owner) {
            if (switched != null) clearSwitched();
            storePending = true;
            storedResident = resident;
            storedResidentGeneration = residentGeneration;
            storedResidentTree = residentTree;
            storedResidentTips = residentTips;
            storedResidentOrigin = residentOrigin;
            storedResidentOffset = residentOffset;
            storedResidentLogL = residentLogL;
            storedResidentTable = residentTable;
            storedResidentTreatment = residentTreatment;
            storedResidentPrior = residentPrior;
        }
    }

    @Override
    void restoreState() {
        super.restoreState();
        if (treeChangedSinceStore) {
            recordInts = storedRecordInts;
            recordAges = storedRecordAges;
            recordTree = storedRecordTree;
            recordTips = storedRecordTips;
            recordChangeTimes = storedRecordChangeTimes;
            recordRho = storedRecordRho;
            opsFiltered = storedOpsFiltered;
            recordActive = storedRecordActive;
            recordGeneration = storedRecordGeneration;
            rowsValid = storedRowsValid;
            recordsDirty = storedRecordInts == null;
        }
        treeChangedSinceStore = false;
        synchronized (owner) {
            if (storePending) {
                for (int k = 0; k < switchedCount; k++) {
                    int node = switchedList[k];
                    half[node] ^= 1;
                    nodeRows[node] = storedNodeRows[node];
                    kindOf[node] = storedKindOf[node];
                    switched[node] = false;
                }
                if (switchedCount > 0) halvesVersion++;
                switchedCount = 0;
                resident = storedResident;
                residentGeneration = storedResidentGeneration;
                residentTree = storedResidentTree;
                residentTips = storedResidentTips;
                residentOrigin = storedResidentOrigin;
                residentOffset = storedResidentOffset;
                residentLogL = storedResidentLogL;
                residentTable = storedResidentTable;
                residentTreatment = storedResidentTreatment;
                residentPrior = storedResidentPrior;
            }
            stemValid = false;
            storePending = false;
        }
    }

    @Override
    void acceptState() {
        super.acceptState();
        synchronized (owner) {
            if (switched != null) clearSwitched();
            storePending = false;
        }
    }
}
