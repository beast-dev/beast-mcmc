/*
 * MultiTypeBirthDeathLikelihood.java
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
import dr.math.GammaFunction;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.concurrent.atomic.AtomicBoolean;

/**
 * @author Yucai Shao
 */
public class MultiTypeBirthDeathLikelihood {

    private static final double RELATIVE_HEIGHT_TOLERANCE = 1e-8;

    static double heightTolerance(double rootAge) {
        return RELATIVE_HEIGHT_TOLERANCE * Math.max(1.0, rootAge);
    }

    static final int MAX_TIP_SET_TYPES = 31;

    static int tipSetCode(int mask) {
        if (mask <= 0 || Integer.bitCount(mask) < 2) {
            throw new IllegalArgumentException("an ambiguous tip allows two or more of at most "
                    + MAX_TIP_SET_TYPES + " types; mask " + mask + " does not");
        }
        return ~mask;
    }

    static int allowedTypes(int code) {
        int mask = ~code;
        if (code >= 0 || Integer.bitCount(mask) < 2) {
            throw new IllegalArgumentException(code + " is not the code of an ambiguous tip");
        }
        return mask;
    }

    static final int TIP = 0, SAMPLED_ANCESTOR = 1, BIRTH = 2;

    private MultiTypeBirthDeathFlowTable rateTable;
    private double[][] treatment;
    private double offset;
    private final int typeCount;
    private final int epochCount;
    private final boolean cladogenetic;

    private MultiTypeBirthDeathFlowTable flow;

    private long rateGeneration = -1;

    private MultiTypeBirthDeathFlowTable storedRateTable;
    private MultiTypeBirthDeathFlowTable storedFlow;
    private double[][][] storedBranchScratch;
    private double[][] storedTreatment;
    private double storedOffset;
    private long storedRateGeneration = -1;

    protected MultiTypeBirthDeathLikelihood(int typeCount, int epochCount, boolean cladogenetic) {
        this.typeCount = typeCount;
        this.epochCount = epochCount;
        this.cladogenetic = cladogenetic;

        this.rowTarget = new double[typeCount];
        this.rowFirst = new double[typeCount];
        this.rowSecond = new double[typeCount];
        this.rowExtinction = new double[typeCount];

        this.bufferE = new double[typeCount];
        this.liftedAdjoint = new double[typeCount];
        this.tipExtinctionSource = new double[typeCount];
        this.adjointCurrent = new double[typeCount];
        this.rootBirthAdjoint = new double[typeCount];
        this.rootCrossAdjoint = cladogenetic ? new double[typeCount * typeCount] : null;
        this.rootExtinctionAdjoint = new double[typeCount];
        this.ageExtinction = new double[typeCount];
        this.ageShift = new double[typeCount];
        this.ageProduct = new double[typeCount];
        this.ageSlope = new double[typeCount];
        this.branchEnds = new double[2][2][typeCount];

        this.pointDiagonal = new double[typeCount];
        this.pointRowTimesR = new double[typeCount];
        this.extinctionSource = new double[typeCount];
    }

    MultiTypeBirthDeathLikelihood(MultiTypeBirthDeathFlowTable table, double offset) {
        this(table.getTypeCount(), table.getEpochCount(), table.isCladogenetic());
        this.rateTable = table;
        this.offset = offset;
    }

    protected void setRates(MultiTypeBirthDeathFlowTable table, double[][] treatment, double finalSampleOffset,
                            int nodeCount) {
        setRateState(table, treatment, finalSampleOffset);
        flow = builtOrNull(table);
        branchScratch = flow == null ? null : flow.newBranchScratch();
    }

    final void setRateState(MultiTypeBirthDeathFlowTable table, double[][] treatment, double finalSampleOffset) {
        if (table.getTypeCount() != typeCount || table.getEpochCount() != epochCount
                || table.isCladogenetic() != cladogenetic) {
            throw new IllegalArgumentException("the flow table has another shape than the core");
        }
        flow = null;
        branchScratch = null;
        releaseFlowAdjoint();
        clearRootTerm();
        rateTable = table;
        this.treatment = treatment;
        offset = finalSampleOffset;
        resetPassState();
    }

    private static MultiTypeBirthDeathFlowTable builtOrNull(MultiTypeBirthDeathFlowTable table) {
        try {
            table.buildPropagators();
            return table;
        } catch (ArithmeticException refused) {
            return null;
        }
    }

    /**
     * Declares that every dirty node's density has just been refreshed -- by this class, or by a
     * subclass that evaluates through another engine. Only a pass that ran to completion may say
     * so; see the comment in evaluatePass.
     */
    void densitiesRefreshed() {
        allDirty = false;
        densityTolerance = heightTolerance;
    }

    boolean isAllDirty() {
        return allDirty;
    }

    private void resetPassState() {
        allDirty = true;
        if (mark != null) Arrays.fill(mark, false);
        if (recordLower != null) Arrays.fill(recordLower, Double.NaN);
    }

    void setRateGeneration(long generation) { rateGeneration = generation; }

    long getRateGeneration() { return rateGeneration; }

    double getMaxAge() {
        if (rateTable == null) throw new IllegalStateException("the core has no rate state yet");
        return rateTable.getMaxAge();
    }

    MultiTypeBirthDeathFlowTable getRateTable() { return rateTable; }

    MultiTypeBirthDeathFlowTable getTable() { return flow; }

    MultiTypeBirthDeathLikelihood javaCore() { return this; }

    double[][] getTreatment() { return treatment; }

    double getOffset() { return offset; }

    MultiTypeBirthDeathSerialSamplingModel.RootKind getRootKind() { return rootKind; }

    double getRootTermAge() { return rootTermAge; }

    boolean conditionsOnSurvival() { return conditionOnSurvival; }

    double getClusterConditioning() { return clusterConditioning; }

    private int gradientDimension() {
        return MultiTypeBirthDeathSerialSamplingModel.gradientDimension(typeCount, epochCount, cladogenetic);
    }

    int birthIndex(int epoch, int type) {
        return MultiTypeBirthDeathSerialSamplingModel.birthIndex(typeCount, cladogenetic, epoch, type);
    }

    int deathIndex(int epoch, int type) {
        return MultiTypeBirthDeathSerialSamplingModel.deathIndex(typeCount, cladogenetic, epoch, type);
    }

    int samplingIndex(int epoch, int type) {
        return MultiTypeBirthDeathSerialSamplingModel.samplingIndex(typeCount, cladogenetic, epoch, type);
    }

    int migrationIndex(int epoch, int from, int to) {
        return MultiTypeBirthDeathSerialSamplingModel.migrationIndex(typeCount, cladogenetic, epoch, from, to);
    }

    int crossIndex(int epoch, int from, int to) {
        return MultiTypeBirthDeathSerialSamplingModel.crossIndex(typeCount, cladogenetic, epoch, from, to);
    }

    int operationCount;
    boolean[] nodeDirty;
    private int[] lastVisited;
    private int visitPass;
    private boolean allDirty = true;
    // The tolerance the stored densities were actually built with. Comparing against this
    // rather than against heightTolerance keeps the guard symmetric: restoreState rolls that
    // field back for a rejected move, but it does not roll the densities back.
    private double densityTolerance = Double.NaN;
    int[] postorder;
    int[] kind;
    int[] epoch;
    int[] type;
    int[] childCount;
    double[] age;
    int[][] child;
    double[][] childAge;

    private double heightTolerance;
    private int sampledAncestorCount;
    private int leafCount;
    private double rootAge;
    private boolean ordered = true;
    private int rootNodeNumber;

    void traverse(Tree tree, int[] tipTypes) {
        if (postorder == null || postorder.length != tree.getNodeCount()) allocateOperations(tree.getNodeCount());
        operationCount = 0;
        operationsStale = false;
        traversedSinceStore = true;
        rootNodeNumber = tree.getRoot().getNumber();
        sampledAncestorCount = 0;
        leafCount = tree.getExternalNodeCount();
        ordered = true;
        rootAge = tree.getNodeHeight(tree.getRoot()) + offset;
        double tolerance = heightTolerance(rootAge);
        if (tolerance != densityTolerance) allDirty = true;
        heightTolerance = tolerance;
        visitPass++;

        visit(tree, tree.getRoot(), tipTypes);
    }

    private void allocateOperations(int nodeCount) {
        allDirty = true;
        nodeDirty = new boolean[nodeCount];
        lastVisited = new int[nodeCount];
        Arrays.fill(lastVisited, -1);
        visitPass = 0;
        postorder = new int[nodeCount];
        kind = new int[nodeCount];
        epoch = new int[nodeCount];
        type = new int[nodeCount];
        childCount = new int[nodeCount];
        age = new double[nodeCount];
        child = new int[nodeCount][2];
        childAge = new double[nodeCount][2];
    }

    private void append(int node, int kind, double age, int epoch, int type, int children) {
        postorder[operationCount++] = node;
        this.kind[node] = kind;
        this.age[node] = age;
        this.epoch[node] = epoch;
        this.type[node] = type;
        childCount[node] = children;
        if (child[node].length < children) {
            child[node] = new int[children];
            childAge[node] = new double[children];
        }
    }

    /**
     * Collects the post-order operations, and reports whether this node's density has to be
     * recomputed. A node is clean when its own geometry is bit-for-bit what it was on the last
     * pass and every child below it was clean, so its stored density still stands. The whole
     * operation list is still built, because the gradient sweep walks it in reverse.
     */
    private boolean visit(Tree tree, NodeRef node, int[] tipTypes) {
        double height = tree.getNodeHeight(node);
        double age = height + offset;
        int epoch = rateTable.getEpochIndex(age);

        if (tree.isExternal(node)) {
            int number = node.getNumber();
            boolean dirty = allDirty || lastVisited[number] != visitPass - 1
                    || kind[number] != TIP || this.age[number] != age
                    || this.epoch[number] != epoch || type[number] != tipTypes[number]
                    || childCount[number] != 0;
            lastVisited[number] = visitPass;
            append(number, TIP, age, epoch, tipTypes[number], 0);
            nodeDirty[number] = dirty;
            return dirty;
        }

        NodeRef ancestor = findSampledAncestorChild(tree, node, height, heightTolerance);

        if (ancestor != null) {
            NodeRef continuing = null;
            for (int c = 0; c < tree.getChildCount(node); c++) {
                NodeRef kid = tree.getChild(node, c);
                if (kid.getNumber() != ancestor.getNumber()) continuing = kid;
            }
            boolean below = visit(tree, continuing, tipTypes);
            sampledAncestorCount++;
            int number = node.getNumber();
            double continuingAge = tree.getNodeHeight(continuing) + offset;
            boolean dirty = below || allDirty || lastVisited[number] != visitPass - 1
                    || kind[number] != SAMPLED_ANCESTOR
                    || this.age[number] != age || this.epoch[number] != epoch
                    || type[number] != tipTypes[ancestor.getNumber()] || childCount[number] != 1
                    || child[number][0] != continuing.getNumber()
                    || childAge[number][0] != continuingAge;
            lastVisited[number] = visitPass;
            append(number, SAMPLED_ANCESTOR, age, epoch, tipTypes[ancestor.getNumber()], 1);
            child[number][0] = continuing.getNumber();
            childAge[number][0] = continuingAge;
            nodeDirty[number] = dirty;
            ordered &= isOrdered(number);
            return dirty;
        }

        int children = tree.getChildCount(node);
        boolean below = false;
        for (int c = 0; c < children; c++) below |= visit(tree, tree.getChild(node, c), tipTypes);
        int number = node.getNumber();
        boolean dirty = below || allDirty || lastVisited[number] != visitPass - 1
                || kind[number] != BIRTH || this.age[number] != age
                || this.epoch[number] != epoch || childCount[number] != children;
        lastVisited[number] = visitPass;
        for (int c = 0; !dirty && c < children; c++) {
            NodeRef kid = tree.getChild(node, c);
            dirty = child[number][c] != kid.getNumber()
                    || childAge[number][c] != tree.getNodeHeight(kid) + offset;
        }
        append(number, BIRTH, age, epoch, -1, children);
        for (int c = 0; c < children; c++) {
            NodeRef kid = tree.getChild(node, c);
            child[number][c] = kid.getNumber();
            childAge[number][c] = tree.getNodeHeight(kid) + offset;
        }
        nodeDirty[number] = dirty;
        ordered &= isOrdered(number);
        return dirty;
    }

    private boolean isOrdered(int node) {
        for (int c = 0; c < childCount[node]; c++) {
            if (childAge[node][c] > age[node] + heightTolerance) return false;
        }
        return true;
    }

    boolean isOrdered() { return ordered; }

    static NodeRef findSampledAncestorChild(Tree tree, NodeRef node, double age, double tolerance) {
        if (tree.getChildCount(node) != 2) return null;
        for (int c = 0; c < 2; c++) {
            NodeRef child = tree.getChild(node, c);
            if (tree.isExternal(child)
                    && Math.abs(tree.getNodeHeight(child) - age) < tolerance) {
                return child;
            }
        }
        return null;
    }

    private boolean isPresentDaySample(double age, int type) {
        return isPresentDaySampleAt(age, type, heightTolerance);
    }

    boolean isPresentDaySampleAt(double age, int type, double tolerance) {
        if (type >= 0) return age < tolerance && rateTable.getRhoSampling(type) > 0.0;
        if (!(age < tolerance)) return false;
        for (int m = allowedTypes(type); m != 0; m &= m - 1) {
            if (rateTable.getRhoSampling(Integer.numberOfTrailingZeros(m)) > 0.0) return true;
        }
        return false;
    }

    int getOperationCount() {
        if (operationsStale) {
            throw new IllegalStateException("the traversal's operations describe a rejected proposal; "
                    + "traverse the tree again before reading them");
        }
        return operationCount;
    }

    int getSampledAncestorCount() { return sampledAncestorCount; }

    int getLeafCount() { return leafCount; }

    double getRootAge() { return rootAge; }

    int getRootNodeNumber() { return rootNodeNumber; }

    private boolean stored;
    private boolean traversedSinceStore;
    private boolean operationsStale;

    private int storedSampledAncestorCount, storedLeafCount, storedRootNodeNumber;
    private boolean storedOrdered, storedOperationsStale;
    private double storedRootAge, storedHeightTolerance;

    void storeState() {
        storedRateGeneration = rateGeneration;
        storedRateTable = rateTable;
        storedFlow = flow;
        storedBranchScratch = branchScratch;
        storedTreatment = treatment;
        storedOffset = offset;
        storedSampledAncestorCount = sampledAncestorCount;
        storedLeafCount = leafCount;
        storedRootNodeNumber = rootNodeNumber;
        storedOrdered = ordered;
        storedOperationsStale = operationsStale;
        storedRootAge = rootAge;
        storedHeightTolerance = heightTolerance;
        traversedSinceStore = false;
        stored = true;
    }

    void restoreState() {
        if (rateTable != storedRateTable) releaseFlowAdjoint();
        if (rateTable != storedRateTable || rateGeneration != storedRateGeneration) resetPassState();
        rateGeneration = storedRateGeneration;
        rateTable = storedRateTable;
        flow = storedFlow;
        branchScratch = storedBranchScratch;
        treatment = storedTreatment;
        offset = storedOffset;
        clearRootTerm();
        if (!stored) return;
        sampledAncestorCount = storedSampledAncestorCount;
        leafCount = storedLeafCount;
        rootNodeNumber = storedRootNodeNumber;
        ordered = storedOrdered;
        operationsStale = storedOperationsStale || traversedSinceStore;
        rootAge = storedRootAge;
        heightTolerance = storedHeightTolerance;
        traversedSinceStore = false;
        stored = false;
    }

    void acceptState() {
        traversedSinceStore = false;
        stored = false;
    }

    private MultiTypeBirthDeathSerialSamplingModel.RootKind rootKind;
    private double rootTermAge;
    private double originAge;
    private boolean conditionOnSurvival;
    private double[] rootPrior;
    private Object[] stem;
    private double stemNorm = Double.NaN;
    private MultiTypeBirthDeathFlowTable termTable;
    private double[] clusterValues;
    private double[] clusterNormaliser;
    private double clusterConditioning = Double.NaN;

    private void setRootTerm(MultiTypeBirthDeathSerialSamplingModel.RootKind kind, double rootAge, double originAge,
                             boolean conditionOnSurvival, double[] prior, Object[] stem, double stemNorm,
                             MultiTypeBirthDeathFlowTable termTable, double[] clusterValues,
                             double[] clusterNormaliser, double clusterConditioning) {
        this.rootKind = kind;
        this.rootTermAge = rootAge;
        this.originAge = originAge;
        this.conditionOnSurvival = conditionOnSurvival;
        this.rootPrior = prior;
        this.stem = stem;
        this.stemNorm = stemNorm;
        this.termTable = termTable;
        this.clusterValues = clusterValues;
        this.clusterNormaliser = clusterNormaliser;
        this.clusterConditioning = clusterConditioning;
    }

    private void clearRootTerm() {
        setRootTerm(null, 0.0, 0.0, false, null, null, Double.NaN, null, null, null, Double.NaN);
    }

    void setRootConditioning(double[] prior, double rootAge) {
        setRootTerm(MultiTypeBirthDeathSerialSamplingModel.RootKind.ROOT, rootAge, 0.0, false, prior, null,
                Double.NaN, null, null, null, Double.NaN);
    }

    void setOriginTerm(double[] prior, double rootAge, double originAge, boolean conditionOnSurvival) {
        setRootTerm(MultiTypeBirthDeathSerialSamplingModel.RootKind.ORIGIN, rootAge, originAge, conditionOnSurvival,
                prior, null, Double.NaN, null, null, null, Double.NaN);
    }

    void setProfileTerm(MultiTypeBirthDeathFlowTable table, double[] prior, Object[] stem, double stemNorm,
                        double rootAge) {
        setRootTerm(MultiTypeBirthDeathSerialSamplingModel.RootKind.PROFILE, rootAge, 0.0, false, prior, stem,
                stemNorm, table, null, null, Double.NaN);
    }

    boolean setClusterTerm(MultiTypeBirthDeathFlowTable table, double[] prior, Object[] stem, double stemNorm,
                           double rootAge) {
        double[] values = table.readCluster(rootAge);
        double[] normaliser = table.clusterNormaliser(rootAge, values);
        double wc = dot(prior, normaliser);
        if (!(wc > 0.0) || Double.isInfinite(wc)) {
            clearRootTerm();
            return false;
        }
        setRootTerm(MultiTypeBirthDeathSerialSamplingModel.RootKind.CLUSTER, rootAge, 0.0, false, prior, stem,
                stemNorm, table, values, normaliser, wc);
        return true;
    }

    static double dot(double[] w, double[] x) {
        double sum = 0.0;
        for (int i = 0; i < w.length; i++) sum += w[i] * x[i];
        return sum;
    }

    boolean hasOrigin() { return rootKind == MultiTypeBirthDeathSerialSamplingModel.RootKind.ORIGIN; }

    boolean needsSweep() {
        return rootKind == MultiTypeBirthDeathSerialSamplingModel.RootKind.PROFILE
                || rootKind == MultiTypeBirthDeathSerialSamplingModel.RootKind.CLUSTER;
    }

    double[] getRootPrior() { return rootPrior; }

    double getOriginAge() { return originAge; }

    private static double kappa(int leafCount, int sampledAncestorCount) {
        return (leafCount - sampledAncestorCount - 1) * Math.log(2.0) - GammaFunction.lnGamma(leafCount + 1);
    }

    private double logCorrection(int leafCount, int sampledAncestorCount, double rootAge) {
        switch (rootKind) {
            case CLUSTER:
                return kappa(leafCount, sampledAncestorCount) - Math.log(clusterConditioning);
            case ORIGIN: {
                if (!conditionOnSurvival) return kappa(leafCount, sampledAncestorCount);
                double[] e = new double[rootPrior.length];
                rateTable.getExtinctionHermite(originAge, e);
                return kappa(leafCount, sampledAncestorCount) - Math.log(1.0 - dot(rootPrior, e));
            }
            default:
                return kappa(leafCount, sampledAncestorCount)
                        - Math.log(weightedNormaliser(rateTable, rootAge, rootPrior, new double[rootPrior.length]));
        }
    }

    static double weightedNormaliser(MultiTypeBirthDeathFlowTable table, double age, double[] w,
                                     double[] extinctionOut) {
        int d = table.getTypeCount();
        table.getExtinctionHermite(age, extinctionOut);
        int epoch = table.getEpochIndex(age);
        double sum = 0.0;
        for (int i = 0; i < d; i++) {
            double survive = 1.0 - extinctionOut[i];
            sum += table.getBirthRate(epoch, i) * w[i] * survive * survive;
            if (!table.isCladogenetic()) continue;
            for (int j = 0; j < d; j++) {
                if (i == j) continue;
                sum += table.getCrossBirthRate(epoch, i, j) * w[i] * survive * (1.0 - extinctionOut[j]);
            }
        }
        return sum;
    }

    static void normaliser(MultiTypeBirthDeathFlowTable table, double age, double[] out) {
        int d = table.getTypeCount();
        double[] e = new double[d];
        table.getExtinctionHermite(age, e);
        int epoch = table.getEpochIndex(age);
        for (int i = 0; i < d; i++) {
            double survive = 1.0 - e[i];
            double v = table.getBirthRate(epoch, i) * survive * survive;
            if (table.isCladogenetic()) {
                for (int j = 0; j < d; j++) {
                    if (i == j) continue;
                    v += table.getCrossBirthRate(epoch, i, j) * survive * (1.0 - e[j]);
                }
            }
            out[i] = v;
        }
    }

    static void minusLogNormaliserAdjoint(MultiTypeBirthDeathFlowTable table, int epoch, double[] e, double[] w,
                                          double weightedNormaliser, double[] birthOut, double[] crossOut,
                                          double[] extinctionOut) {
        int d = table.getTypeCount();
        boolean cladogenetic = table.isCladogenetic();
        for (int i = 0; i < d; i++) {
            double survive = 1.0 - e[i];
            birthOut[i] = -(w[i] * survive * survive / weightedNormaliser);
            double toExtinction = 2.0 * table.getBirthRate(epoch, i) * w[i] * survive;
            if (cladogenetic) {
                for (int j = 0; j < d; j++) {
                    if (i == j) continue;
                    toExtinction += table.getCrossBirthRate(epoch, i, j) * w[i] * (1.0 - e[j]);
                    toExtinction += table.getCrossBirthRate(epoch, j, i) * w[j] * (1.0 - e[j]);
                    crossOut[i * d + j] = -(w[i] * survive * (1.0 - e[j]) / weightedNormaliser);
                }
            }
            extinctionOut[i] = toExtinction / weightedNormaliser;
        }
    }

    private double[] rootSeed(double[] density) {
        int d = rootPrior.length;
        double sum = dot(rootPrior, density);
        double[] seed = new double[d];
        for (int i = 0; i < d; i++) seed[i] = rootPrior[i] / sum;
        return seed;
    }

    private void originExtinctionCotangent(double[] extinctionAtOrigin, double[] out) {
        double extinct = dot(rootPrior, extinctionAtOrigin);
        for (int i = 0; i < rootPrior.length; i++) out[i] = rootPrior[i] / (1.0 - extinct);
    }

    double stemDerivative(MultiTypeBirthDeathFlowTable table, double[] top) {
        int d = table.getTypeCount();
        int epoch = table.getEpochIndex(originAge);
        double[] e = new double[d];
        double[] shift = new double[d];
        double[] slope = new double[d];
        table.getExtinctionHermite(originAge, e);
        table.generatorShift(epoch, e, shift);
        table.applyGenerator(epoch, e, shift, top, slope);
        double derivative = dot(rootPrior, slope) / dot(rootPrior, top);
        if (conditionOnSurvival) {
            double[] eSlope = new double[d];
            table.extinctionDerivative(e, epoch, eSlope);
            derivative += dot(rootPrior, eSlope) / (1.0 - dot(rootPrior, e));
        }
        return derivative;
    }

    static int[][] groups(MultiTypeBirthDeathLikelihood[] cores) {
        boolean anyCluster = false, allCluster = true;
        for (MultiTypeBirthDeathLikelihood core : cores) {
            boolean cluster = core.rootKind == MultiTypeBirthDeathSerialSamplingModel.RootKind.CLUSTER;
            anyCluster |= cluster;
            allCluster &= cluster;
        }
        if (anyCluster && !allCluster) {
            throw new IllegalArgumentException("a forest gradient takes every tree in the cluster form, or none");
        }
        List<int[]> out = new ArrayList<int[]>();
        boolean[] done = new boolean[cores.length];
        int[] members = new int[cores.length];
        for (int i = 0; i < cores.length; i++) {
            if (done[i] || !cores[i].needsSweep()) continue;
            int size = 0;
            for (int j = i; j < cores.length; j++) {
                if (done[j] || !cores[i].sharesTables(cores[j])) continue;
                done[j] = true;
                members[size++] = j;
            }
            out.add(Arrays.copyOf(members, size));
        }
        return out.toArray(new int[0][]);
    }

    private boolean sharesTables(MultiTypeBirthDeathLikelihood other) {
        if (other.rootKind != rootKind) return false;
        return MultiTypeBirthDeathFlowTable.sameStem(stem, other.stem) && other.termTable == termTable;
    }

    static void sweepRootTerms(MultiTypeBirthDeathLikelihood[] group, double[][] rootDensities,
                               MultiTypeBirthDeathLikelihood sums) {
        if (group.length == 0) return;
        MultiTypeBirthDeathSerialSamplingModel.RootKind kind = group[0].rootKind;
        if (kind != MultiTypeBirthDeathSerialSamplingModel.RootKind.PROFILE
                && kind != MultiTypeBirthDeathSerialSamplingModel.RootKind.CLUSTER) {
            throw new IllegalArgumentException("a " + kind + " root term runs no sweep");
        }
        for (MultiTypeBirthDeathLikelihood term : group) {
            if (term.rootKind != kind) throw new IllegalArgumentException("roots of two kinds in one sweep");
        }
        if (kind == MultiTypeBirthDeathSerialSamplingModel.RootKind.PROFILE) {
            profileSweep(group, rootDensities, sums);
        } else {
            clusterSweep(group, rootDensities, sums);
        }
    }

    private static void profileSweep(MultiTypeBirthDeathLikelihood[] group, double[][] rootDensities,
                                     MultiTypeBirthDeathLikelihood sums) {
        Object[] weights = group[0].stem;
        double[] ages = new double[group.length];
        double[][] seeds = new double[group.length][];
        for (int c = 0; c < group.length; c++) {
            MultiTypeBirthDeathLikelihood term = group[c];
            if (!MultiTypeBirthDeathFlowTable.sameStem(term.stem, weights)) {
                throw new IllegalArgumentException("roots of two stem weights in one sweep");
            }
            int d = term.rootPrior.length;
            double[] normaliser = new double[d];
            normaliser(MultiTypeBirthDeathFlowTable.stemTable(term.stem), term.rootTermAge, normaliser);
            ages[c] = term.rootTermAge;
            seeds[c] = new double[d];
            MultiTypeBirthDeathFlowTable.stemSeed(term.rootPrior, term.stemNorm, rootDensities[c], normaliser,
                    seeds[c]);
        }
        MultiTypeBirthDeathFlowTable.stemTable(weights).sweepStemWeight(weights, ages, seeds, sums);
    }

    private static void clusterSweep(MultiTypeBirthDeathLikelihood[] group, double[][] rootDensities,
                                     MultiTypeBirthDeathLikelihood sums) {
        MultiTypeBirthDeathFlowTable table = group[0].termTable;
        Object[] weights = group[0].stem;
        if (table != sums.getRateTable() && !table.sameGrid(sums.getRateTable())) {
            throw new IllegalArgumentException("the inside table and the sink are on different extinction grids");
        }
        double[][][] adjoint = table.newClusterAdjoint();
        double[] ages = weights == null ? null : new double[group.length];
        double[][] seeds = weights == null ? null : new double[group.length][];
        for (int c = 0; c < group.length; c++) {
            MultiTypeBirthDeathLikelihood term = group[c];
            if (term.termTable != table) {
                throw new IllegalArgumentException("roots of two inside tables in one sweep");
            }
            if (!MultiTypeBirthDeathFlowTable.sameStem(term.stem, weights)) {
                throw new IllegalArgumentException("roots of two stem weights in one sweep");
            }
            double[] w = term.rootPrior, normaliser = term.clusterNormaliser;
            int d = w.length;
            double[] cbar = new double[d];
            for (int i = 0; i < d; i++) cbar[i] = -w[i] / term.clusterConditioning;
            table.depositClusterNormaliser(adjoint, term.rootTermAge, term.clusterValues, cbar, sums);
            if (weights != null) {
                ages[c] = term.rootTermAge;
                seeds[c] = new double[d];
                MultiTypeBirthDeathFlowTable.stemSeed(term.rootPrior, term.stemNorm, rootDensities[c], normaliser,
                        seeds[c]);
            }
        }
        if (weights != null) {
            MultiTypeBirthDeathFlowTable.stemTable(weights).sweepStemWeight(weights, ages, seeds, sums);
        }
        table.sweepCluster(adjoint, sums);
    }

    private double[][] density;
    private double[] scaleFactor;
    private double logScaleFactor;

    private final double[] rowTarget;
    private final double[] rowFirst;
    private final double[] rowSecond;
    private final double[] rowExtinction;

    double calculateLogLikelihood(Tree tree, int[] tipTypes) {
        stemOriginAge = Double.NaN;
        if (!withinPieceBudget(tree)) return Double.NEGATIVE_INFINITY;
        if (density == null || density.length != tree.getNodeCount()) {
            allocateDensities(tree.getNodeCount());
        }
        traverse(tree, tipTypes);
        if (!isOrdered()) return Double.NEGATIVE_INFINITY;
        int operationCount = getOperationCount();

        return evaluatePass(operationCount);
    }

    private double evaluatePass(int operationCount) {
        try {
            evaluateSerially(operationCount);
            // Only a pass that ran to completion has refreshed every dirty density, so only
            // such a pass may spend the invalidation. Returning early for an unordered tree, or
            // unwinding below, must leave allDirty standing: otherwise a rate change is
            // forgotten without ever having been applied, and stale densities read as clean.
            densitiesRefreshed();
            return atRoot(getRootNodeNumber(), getLeafCount(), getRootAge());
        } catch (ArithmeticException refused) {
            return Double.NEGATIVE_INFINITY;
        }
    }

    private double atRoot(int rootNode, int leafCount, double rootAge) {
        double[] atRoot = density[rootNode];
        double sum = 0.0;
        if (hasOrigin()) {
            if (originAge < rootAge) return Double.NEGATIVE_INFINITY;
            if (stemTop == null) stemTop = new double[typeCount];
            propagate(rootNode, rootAge, originAge, atRoot, stemTop, true);
            stemOriginAge = originAge;
            for (int i = 0; i < typeCount; i++) sum += rootPrior[i] * stemTop[i];
        } else {
            for (int i = 0; i < typeCount; i++) sum += rootPrior[i] * atRoot[i];
        }
        return Math.log(sum) + logScaleFactor
                + logCorrection(leafCount, getSampledAncestorCount(), rootAge);
    }

    private boolean withinPieceBudget(Tree tree) {
        double rootAge = tree.getNodeHeight(tree.getRoot()) + offset;
        double span = Math.max(rateTable.getMaxAge(), Math.max(rootAge, originAge));
        return withinStepBudget(span);
    }

    private double[] stemTop;
    private double stemOriginAge = Double.NaN;

    double originDerivative() {
        if (stemOriginAge != originAge) {
            throw new IllegalStateException("the last pass was not at this origin age");
        }
        if (!hasOrigin() || stemTop == null) return Double.NaN;
        return stemDerivative(rateTable, stemTop);
    }

    private double[] logNorm;
    private double[] sumTree;
    private int leafBase;
    private boolean[] mark;

    private void allocateDensities(int nodeCount) {
        allDirty = true;
        density = new double[nodeCount][typeCount];
        scaleFactor = new double[nodeCount];
        logNorm = new double[nodeCount];
        leafBase = Integer.highestOneBit(Math.max(1, nodeCount - 1)) << 1;
        sumTree = new double[2 * leafBase];
        mark = new boolean[nodeCount];
        allocateRecord(nodeCount);
    }

    private void evaluateSerially(int operationCount) {
        int[] postorder = this.postorder;
        for (int o = 0; o < operationCount; o++) {
            int node = postorder[o];
            if (nodeDirty[node]) evaluate(node);
            mark[node] = true;
        }
        finishSums();
    }

    private void finishSums() {
        for (int node = 0; node < density.length; node++) {
            sumTree[leafBase + node] = mark[node] ? logNorm[node] : 0.0;
            mark[node] = false;
        }
        for (int i = leafBase - 1; i >= 1; i--) sumTree[i] = sumTree[2 * i] + sumTree[2 * i + 1];
        logScaleFactor = sumTree[1];
    }

    private void evaluate(int node) {
        double[] value;
        switch (kind[node]) {
            case TIP:              value = tipDensity(node); break;
            case SAMPLED_ANCESTOR: value = sampledAncestorDensity(node); break;
            default:               value = birthDensity(node); break;
        }
        System.arraycopy(value, 0, density[node], 0, typeCount);
        rescale(density[node], node);
    }

    private static int firstType(int code) { return code >= 0 ? code : 0; }

    private static int typeMask(int code) { return code >= 0 ? 1 : allowedTypes(code); }

    private double[] tipDensity(int node) {
        int code = type[node];
        int first = firstType(code), mask = typeMask(code);
        int epoch = this.epoch[node];
        double[] result = rowTarget;
        Arrays.fill(result, 0.0);

        if (isPresentDaySample(age[node], code)) {
            for (int m = mask; m != 0; m &= m - 1) {
                int i = first + Integer.numberOfTrailingZeros(m);
                result[i] = rateTable.getRhoSampling(i);
            }
            return result;
        }
        double[] local = rowExtinction;
        rateTable.getExtinctionHermite(age[node], local);
        for (int m = mask; m != 0; m &= m - 1) {
            int i = first + Integer.numberOfTrailingZeros(m);
            double removal = treatment[epoch][i];
            result[i] = (removal + local[i] * (1.0 - removal))
                    * rateTable.getSamplingRate(epoch, i);
        }
        return result;
    }

    private double[] sampledAncestorDensity(int node) {
        double[] lifted = propagateToParent(node, 0, rowFirst);
        int code = type[node];
        int first = firstType(code), mask = typeMask(code);
        int epoch = this.epoch[node];

        double[] result = rowTarget;
        Arrays.fill(result, 0.0);
        for (int m = mask; m != 0; m &= m - 1) {
            int i = first + Integer.numberOfTrailingZeros(m);
            result[i] = rateTable.getSamplingRate(epoch, i)
                    * (1.0 - treatment[epoch][i])
                    * lifted[i];
        }
        return result;
    }

    private double[] birthDensity(int node) {
        int epoch = this.epoch[node];

        if (childCount[node] != 2) {
            throw new IllegalStateException("a birth event must have two children, found "
                    + childCount[node]);
        }
        double[] first = propagateToParent(node, 0, rowFirst);
        double[] second = propagateToParent(node, 1, rowSecond);

        double[] result = rowTarget;
        for (int i = 0; i < typeCount; i++) {
            result[i] = rateTable.getBirthRate(epoch, i) * first[i] * second[i];
        }
        if (!rateTable.isCladogenetic()) return result;

        for (int i = 0; i < typeCount; i++) {
            double cross = 0.0;
            for (int j = 0; j < typeCount; j++) {
                if (i == j) continue;
                cross += rateTable.getCrossBirthRate(epoch, i, j)
                        * (first[i] * second[j] + first[j] * second[i]);
            }
            result[i] += 0.5 * cross;
        }
        return result;
    }

    private double[] propagateToParent(int node, int child, double[] lifted) {
        double[] below = density[this.child[node][child]];
        propagate(this.child[node][child],
                childAge[node][child], age[node], below, lifted, true);
        return lifted;
    }

    private double[] rescale(double[] values, int nodeNumber) {
        logNorm[nodeNumber] = 0.0;
        double norm = 0.0;
        for (double v : values) norm += Math.abs(v);
        scaleFactor[nodeNumber] = norm;
        if (norm > 0.0) {
            for (int i = 0; i < values.length; i++) values[i] /= norm;
            logNorm[nodeNumber] = Math.log(norm);
        }
        return values;
    }

    double[][] getDensities() { return density; }

    private double[][][] branchScratch;

    private double[][][] flowCotangents;

    private boolean depositsIntoLead;

    private double[] recordLower;
    private double[] recordUpper;
    private double[] recordInput;
    private double[] recordLifted;
    private boolean recording = true;

    private void allocateRecord(int nodeCount) {
        recordLower = new double[nodeCount];
        recordUpper = new double[nodeCount];
        Arrays.fill(recordLower, Double.NaN);
        recordInput = new double[nodeCount * typeCount];
        recordLifted = new double[nodeCount * typeCount];
    }

    private void recordBranch(int node, double lower, double upper, double[] in, double[] out) {
        if (!recording || node < 0 || node >= recordLower.length) return;
        int at = node * typeCount;
        System.arraycopy(in, 0, recordInput, at, typeCount);
        System.arraycopy(out, 0, recordLifted, at, typeCount);
        recordUpper[node] = upper;
        recordLower[node] = lower;
    }

    private boolean recordHolds(int node, double lower, double upper, double[] in) {
        if (recordLower == null || node < 0 || node >= recordLower.length || recordLower[node] != lower
                || recordUpper[node] != upper) {
            return false;
        }
        int at = node * typeCount;
        for (int i = 0; i < typeCount; i++) if (recordInput[at + i] != in[i]) return false;
        return true;
    }

    protected void propagate(int node, double lower, double upper, double[] in, double[] out, boolean replay) {
        if (replay && upper > lower && recordHolds(node, lower, upper, in)) {
            System.arraycopy(recordLifted, node * typeCount, out, 0, typeCount);
            return;
        }
        if (flow == null) throw new ArithmeticException("flow table could not be built");
        flow.applyPropagator(lower, upper, in, out, branchScratch);
        if (upper > lower) recordBranch(node, lower, upper, in, out);
    }

    protected void propagateAdjoint(int node, double lower, double upper, double[] stateAtLower,
                                    double[] adjointAtUpper, double[] adjointOut) {
        if (!(upper > lower)) {
            System.arraycopy(adjointAtUpper, 0, adjointOut, 0, typeCount);
            return;
        }
        ensureFlowCotangents();
        flow.applyAdjoint(lower, upper, stateAtLower, adjointAtUpper, adjointOut, flowCotangents, branchScratch);
    }

    protected boolean withinStepBudget(double span) {
        return flow != null && flow.isWithinStepBudget(span);
    }

    private void ensureFlowCotangents() {
        if (flowCotangents == null) flowCotangents = flow.newAdjointAccumulators();
    }

    private void beginBranchPass() {
        if (flowCotangents == null || depositsIntoLead) return;
        MultiTypeBirthDeathFlowTable.clearAccumulators(flowCotangents);
    }

    private void finishBranchAdjoint() {
        if (flowCotangents == null || depositsIntoLead) return;
        flow.sweepAdjoint(flowCotangents, this);
    }

    private void depositInto(MultiTypeBirthDeathLikelihood lead) {
        if (lead == this || lead.flow != flow) {
            throw new IllegalArgumentException("a core deposits only into another core on its flow table");
        }
        lead.ensureFlowCotangents();
        flowCotangents = lead.flowCotangents;
        depositsIntoLead = true;
    }

    private void releaseFlowAdjoint() {
        flowCotangents = null;
        depositsIntoLead = false;
    }

    private double[] gradient;
    private double[][] nodeAdjoint;

    private final double[] bufferE;

    private final double[][][] branchEnds;

    private final AtomicBoolean busy = new AtomicBoolean();

    private final double[] liftedAdjoint;
    private final double[] tipExtinctionSource;
    private final double[] adjointCurrent;

    private final double[] rootBirthAdjoint;
    private final double[] rootCrossAdjoint;
    private final double[] rootExtinctionAdjoint;

    private final double[] sweepRead = new double[MultiTypeBirthDeathFlowTable.READ_SIZE];

    double[] calculateGradient(Tree tree, int[] tipTypes) {
        acquire();
        try {
            return gradientHoldingGuard(tree, tipTypes);
        } finally {
            busy.set(false);
        }
    }

    private double[] gradientHoldingGuard(Tree tree, int[] tipTypes) {
        reversePass(tree, tipTypes);
        if (needsSweep()) {
            MultiTypeBirthDeathLikelihood sums = new MultiTypeBirthDeathLikelihood(rateTable, 0.0);
            sweepRootTerms(new MultiTypeBirthDeathLikelihood[]{this}, new double[][]{rootDensity()}, sums);
            absorb(sums);
        }
        finishBranchAdjoint();
        return completeGradient();
    }

    private void acquire() {
        if (!busy.compareAndSet(false, true)) throw busyError();
    }

    private static IllegalStateException busyError() {
        return new IllegalStateException("two gradients of one MTBD model are running at once; they would share its "
                + "replay buffers");
    }

    static final int COUNT_MIGRATION = 0, COUNT_HIDDEN_SWITCH = 1, COUNT_HIDDEN_KEPT = 2, COUNT_HIDDEN_SAME = 3,
            COUNT_OBSERVED_TIME = 4, COUNT_NODE_SAME = 5, COUNT_NODE_CROSS = 6, COUNT_UNOBSERVED_DEATH = 7,
            COUNT_UNOBSERVED_SAME = 8, COUNT_UNOBSERVED_CROSS = 9, COUNT_UNOBSERVED_MIGRATION = 10,
            COUNT_UNOBSERVED_TIME = 11, COUNT_UNSAMPLED_AT_PRESENT = 12, COUNT_TIPS_NOT_REMOVED = 13, COUNT_ROWS = 14;

    private double[][] counts;

    double[][] countEvents(Tree tree, int[] tipTypes) {
        if (needsSweep()) {
            throw new IllegalStateException("event counts take the root prior alone; they run no root-term sweep");
        }
        double[][] block = newCounts(typeCount);
        acquire();
        try {
            counts = block;
            gradientHoldingGuard(tree, tipTypes);
        } finally {
            counts = null;
            releaseFlowAdjoint();
            busy.set(false);
        }
        return block;
    }

    private static double[][] newCounts(int d) {
        double[][] block = new double[COUNT_ROWS][];
        block[COUNT_MIGRATION] = new double[d * d];
        block[COUNT_HIDDEN_SWITCH] = new double[d * d];
        block[COUNT_HIDDEN_KEPT] = new double[d * d];
        block[COUNT_HIDDEN_SAME] = new double[d];
        block[COUNT_OBSERVED_TIME] = new double[d];
        block[COUNT_NODE_SAME] = new double[d];
        block[COUNT_NODE_CROSS] = new double[d * d];
        block[COUNT_UNOBSERVED_DEATH] = new double[d];
        block[COUNT_UNOBSERVED_SAME] = new double[d];
        block[COUNT_UNOBSERVED_CROSS] = new double[d * d];
        block[COUNT_UNOBSERVED_MIGRATION] = new double[d * d];
        block[COUNT_UNOBSERVED_TIME] = new double[d];
        block[COUNT_UNSAMPLED_AT_PRESENT] = new double[d];
        block[COUNT_TIPS_NOT_REMOVED] = new double[d];
        return block;
    }

    private void countBranch(int epoch, double[] e, double[][] generatorAdjoint) {
        final int d = typeCount;
        final MultiTypeBirthDeathFlowTable rates = rateTable;
        final double[] migration = counts[COUNT_MIGRATION];
        final double[] hiddenSwitch = counts[COUNT_HIDDEN_SWITCH];
        final double[] hiddenKept = counts[COUNT_HIDDEN_KEPT];
        final double[] hiddenSame = counts[COUNT_HIDDEN_SAME];
        final double[] observedTime = counts[COUNT_OBSERVED_TIME];
        for (int a = 0; a < d; a++) {
            double diagonal = generatorAdjoint[a][a];
            observedTime[a] += diagonal;
            hiddenSame[a] += 2.0 * rates.getBirthRate(epoch, a) * e[a] * diagonal;
            for (int b = 0; b < d; b++) {
                if (b == a) continue;
                double entry = generatorAdjoint[a][b];
                double cross = rates.getCrossBirthRate(epoch, a, b);
                migration[a * d + b] += rates.getMigrationRate(epoch, a, b) * entry;
                hiddenSwitch[a * d + b] += cross * e[a] * entry;
                hiddenKept[a * d + b] += cross * e[b] * diagonal;
            }
        }
    }

    private void countBranchSlope(int epoch, double[] extinctionSlope, double[][] slopeCotangent) {
        final int d = typeCount;
        final MultiTypeBirthDeathFlowTable rates = rateTable;
        final double[] hiddenSwitch = counts[COUNT_HIDDEN_SWITCH];
        final double[] hiddenKept = counts[COUNT_HIDDEN_KEPT];
        final double[] hiddenSame = counts[COUNT_HIDDEN_SAME];
        for (int a = 0; a < d; a++) {
            double diagonal = slopeCotangent[a][a];
            hiddenSame[a] += 2.0 * rates.getBirthRate(epoch, a) * extinctionSlope[a] * diagonal;
            for (int b = 0; b < d; b++) {
                if (b == a) continue;
                double cross = rates.getCrossBirthRate(epoch, a, b);
                hiddenSwitch[a * d + b] += cross * extinctionSlope[a] * slopeCotangent[a][b];
                hiddenKept[a * d + b] += cross * extinctionSlope[b] * diagonal;
            }
        }
    }

    private void countBirthNode(int epoch, double[] adjoint, double[] first, double[] second) {
        final int d = typeCount;
        final MultiTypeBirthDeathFlowTable rates = rateTable;
        final double[] nodeSame = counts[COUNT_NODE_SAME];
        final double[] nodeCross = counts[COUNT_NODE_CROSS];
        for (int i = 0; i < d; i++) {
            nodeSame[i] += rates.getBirthRate(epoch, i) * adjoint[i] * first[i] * second[i];
            for (int j = 0; j < d; j++) {
                if (j == i) continue;
                nodeCross[i * d + j] += 0.5 * rates.getCrossBirthRate(epoch, i, j) * adjoint[i]
                        * (first[i] * second[j] + first[j] * second[i]);
            }
        }
    }

    private void countUnobserved(int epoch, double[] e, double[] adjointE, double weight) {
        final int d = typeCount;
        final MultiTypeBirthDeathFlowTable rates = rateTable;
        final double[] unobservedDeath = counts[COUNT_UNOBSERVED_DEATH];
        final double[] unobservedSame = counts[COUNT_UNOBSERVED_SAME];
        final double[] unobservedTime = counts[COUNT_UNOBSERVED_TIME];
        final double[] unobservedMigration = counts[COUNT_UNOBSERVED_MIGRATION];
        final double[] unobservedCross = counts[COUNT_UNOBSERVED_CROSS];
        for (int a = 0; a < d; a++) {
            double w = weight * adjointE[a];
            if (w == 0.0) continue;
            double ea = e[a];
            unobservedDeath[a] += w * rates.getDeathRate(epoch, a);
            unobservedSame[a] += w * rates.getBirthRate(epoch, a) * ea * ea;
            unobservedTime[a] += w * ea;
            for (int b = 0; b < d; b++) {
                if (b == a) continue;
                unobservedMigration[a * d + b] += w * rates.getMigrationRate(epoch, a, b) * e[b];
                unobservedCross[a * d + b] += w * rates.getCrossBirthRate(epoch, a, b) * ea * e[b];
            }
        }
    }

    private void countSerialTip(int type, double removal, double extinction, double weight) {
        double notRemoved = (1.0 - removal) * extinction;
        counts[COUNT_TIPS_NOT_REMOVED][type] += weight * (notRemoved / (removal + notRemoved));
    }

    private void countPresent(double[] costate) {
        final double[] unsampledAtPresent = counts[COUNT_UNSAMPLED_AT_PRESENT];
        for (int a = 0; a < typeCount; a++) {
            unsampledAtPresent[a] = (1.0 - rateTable.getRhoSampling(a)) * costate[a];
        }
    }

    private double[] nodeAges;
    private final double[] ageExtinction;
    private final double[] ageShift;
    private final double[] ageProduct;
    private final double[] ageSlope;

    private boolean ratesWanted() { return nodeAges == null; }

    double[] calculateNodeAgeGradient(Tree tree, int[] tipTypes) {
        double[] ages = new double[tree.getNodeCount()];
        acquire();
        try {
            if (counts != null) throw new IllegalStateException("event counts take no node-age derivative");
            nodeAges = ages;
            reversePass(tree, tipTypes);
            return ages;
        } finally {
            nodeAges = null;
            busy.set(false);
        }
    }

    private double generatorForm(int epoch, double age, double[] a, double[] x) {
        rateTable.getExtinctionHermite(age, ageExtinction);
        rateTable.generatorShift(epoch, ageExtinction, ageShift);
        rateTable.applyGenerator(epoch, ageExtinction, ageShift, x, ageProduct);
        double sum = 0.0;
        for (int i = 0; i < typeCount; i++) sum += a[i] * ageProduct[i];
        return sum;
    }

    private double[] rootDensity() {
        return getDensities()[getRootNodeNumber()];
    }

    private void absorb(MultiTypeBirthDeathLikelihood light) {
        if (light.getRateTable() != rateTable && !light.getRateTable().sameGrid(rateTable)) {
            throw new IllegalArgumentException("the root-term sweep ran on another extinction grid");
        }
        if (light.isEmpty()) return;
        double[] terms = light.rateGradient();
        for (int i = 0; i < terms.length; i++) gradient[i] += terms[i];
        addSources(light);
    }

    private boolean acquireForForest() {
        return busy.compareAndSet(false, true);
    }

    private void releaseForest() {
        busy.set(false);
    }

    private void beginForestSweep(Tree tree, int[] tipTypes) {
        if (!busy.get()) {
            throw new IllegalStateException("a forest sweep needs the core's guard");
        }
        reversePass(tree, tipTypes);
    }

    private double[] endForestSweep() {
        return completeGradient();
    }

    private final List<double[][][]> forestSources = new ArrayList<double[][][]>();

    double[][] forestGradient(MultiTypeBirthDeathLikelihood[] cores, Tree[] trees, int[][] tipTypes) {
        int[][] groups = groups(cores);
        int count = cores.length;
        if (count == 0) return new double[0][];
        if (cores[0] != this) throw new IllegalStateException("a forest gradient runs on its first tree's core");

        int acquired = 0;
        try {
            for (; acquired < count; acquired++) {
                if (!cores[acquired].acquireForForest()) throw busyError();
            }
            return forestGradientHoldingGuards(cores, trees, tipTypes, groups);
        } finally {
            for (int i = 0; i < acquired; i++) cores[i].releaseForest();
        }
    }

    private double[][] forestGradientHoldingGuards(MultiTypeBirthDeathLikelihood[] cores, Tree[] trees,
                                                   int[][] tipTypes, int[][] groups) {
        int count = cores.length;

        int[] tableLead = new int[count];
        int[] channelLead = new int[count];
        Arrays.fill(tableLead, -1);
        Arrays.fill(channelLead, -1);
        for (int i = 0; i < count; i++) {
            MultiTypeBirthDeathFlowTable own = cores[i].getTable();
            if (own == null) continue;
            for (int j = 0; j < i; j++) {
                if (cores[j] != cores[i] && cores[j].getTable() == own) {
                    tableLead[i] = j;
                    break;
                }
            }
        }
        double[][] out = new double[count][];
        try {
            int channels = 0;
            for (int i = 0; i < count; i++) {
                if (channelLead[i] >= 0) continue;
                double[][][] sources = null;
                for (int j = i + 1; j < count; j++) {
                    if (channelLead[j] >= 0 || !cores[i].sharesExtinctionChannel(cores[j])) continue;
                    if (sources == null) {
                        if (forestSources.size() <= channels) {
                            forestSources.add(new double[2][][]);
                        }
                        sources = forestSources.get(channels++);
                        cores[i].fitExtinctionSources(sources);
                        cores[i].useExtinctionSources(sources);
                    }
                    channelLead[j] = i;
                    cores[j].useExtinctionSources(sources);
                }
            }

            for (int i = 0; i < count; i++) {
                if (tableLead[i] >= 0) cores[i].depositInto(cores[tableLead[i]]);
                try {
                    cores[i].beginForestSweep(trees[i], tipTypes[i]);
                } finally {
                    if (tableLead[i] >= 0) cores[i].releaseFlowAdjoint();
                }
            }
            finishBranchAdjoints(cores);
            rootTermSweeps(cores, groups);
            for (int i = 0; i < count; i++) {
                if (channelLead[i] >= 0) cores[i].leaveExtinctionSourcesToLead();
            }
            for (int i = 0; i < count; i++) out[i] = cores[i].endForestSweep();
        } finally {
            for (int i = 0; i < count; i++) {
                cores[i].useExtinctionSources(null);
                if (tableLead[i] >= 0) cores[i].releaseFlowAdjoint();
            }
        }
        return out;
    }

    private static void rootTermSweeps(MultiTypeBirthDeathLikelihood[] cores, int[][] groups) {
        for (int[] group : groups) {
            MultiTypeBirthDeathLikelihood lead = cores[group[0]];
            MultiTypeBirthDeathLikelihood[] members = new MultiTypeBirthDeathLikelihood[group.length];
            double[][] densities = new double[group.length][];
            for (int k = 0; k < group.length; k++) {
                members[k] = cores[group[k]];
                densities[k] = cores[group[k]].rootDensity();
            }
            MultiTypeBirthDeathLikelihood sums = new MultiTypeBirthDeathLikelihood(lead.getRateTable(), 0.0);
            sweepRootTerms(members, densities, sums);
            lead.absorb(sums);
        }
    }

    private static void finishBranchAdjoints(MultiTypeBirthDeathLikelihood[] cores) {
        for (MultiTypeBirthDeathLikelihood core : cores) core.finishBranchAdjoint();
    }

    private void reversePass(Tree tree, int[] tipTypes) {
        extinctionSourcesAbsorbed = false;
        double logL = calculateLogLikelihood(tree, tipTypes);
        if (Double.isNaN(logL) || Double.isInfinite(logL)) {
            throw new ArithmeticException("log likelihood is not finite");
        }
        beginBranchPass();

        gradient = new double[gradientDimension()];
        nodeAdjoint = new double[tree.getNodeCount()][];
        begin(gradient, nodeAges != null ? null : sharedSources);

        switch (rootKind) {
            case ORIGIN:
                seedOrigin();
                break;
            case CLUSTER:
                nodeAdjoint[getRootNodeNumber()] = rootSeed(rootDensity());
                break;
            default:
                seedRoot();
                break;
        }

        int[] postorder = this.postorder;
        for (int o = getOperationCount() - 1; o >= 0; o--) {
            reverse(postorder[o]);
        }
    }

    private boolean extinctionSourcesAbsorbed;

    private boolean sharesExtinctionChannel(MultiTypeBirthDeathLikelihood other) {
        return other != this && other.rateTable == rateTable
                && other.counts == null && counts == null;
    }

    private double[][][] sharedSources;

    private void useExtinctionSources(double[][][] sources) {
        sharedSources = sources;
    }

    private void fitExtinctionSources(double[][][] sources) {
        ensure(sources, rateTable.getGridSize() + 1, rateTable.getSlopeRowCount(), typeCount);
        clear(sources);
    }

    private void leaveExtinctionSourcesToLead() {
        detachSources();
        sharedSources = null;
        extinctionSourcesAbsorbed = true;
    }

    private double[] completeGradient() {
        flushEpochSums(gradient);
        if (extinctionSourcesAbsorbed) {
            extinctionSourcesAbsorbed = false;
            return gradient;
        }
        accumulateExtinctionChannel();
        if (counts != null) countPresent(presentCostate);
        return gradient;
    }

    private void seedRoot() {
        int rootNode = getRootNodeNumber();
        nodeAdjoint[rootNode] = rootSeed(getDensities()[rootNode]);
        if (counts != null) return;

        double rootAge = getRootAge();
        int rootEpoch = rateTable.getEpochIndex(rootAge);
        double normaliser = weightedNormaliser(rateTable, rootAge, rootPrior, bufferE);
        minusLogNormaliserAdjoint(rateTable, rootEpoch, bufferE, rootPrior, normaliser,
                rootBirthAdjoint, rootCrossAdjoint, rootExtinctionAdjoint);

        if (nodeAges != null) rateTable.extinctionDerivative(bufferE, rootEpoch, ageSlope);
        double conditioningSlope = 0.0;
        for (int i = 0; i < typeCount; i++) {
            gradient[birthIndex(rootEpoch, i)] += rootBirthAdjoint[i];
            if (cladogenetic) {
                for (int j = 0; j < typeCount; j++) {
                    if (i != j) gradient[crossIndex(rootEpoch, i, j)] += rootCrossAdjoint[i * typeCount + j];
                }
            }
            addExtinctionSource(rootAge, i, rootExtinctionAdjoint[i]);
            if (nodeAges != null) conditioningSlope += rootExtinctionAdjoint[i] * ageSlope[i];
        }
        if (nodeAges != null) nodeAges[rootNode] += conditioningSlope;
    }

    private void seedOrigin() {
        int rootNode = getRootNodeNumber();
        double rootAge = getRootAge();

        double[] top = replayBranch(0, rootNode, rootAge, originAge);
        reverseBranch(rootNode, rootAge, originAge, rootSeed(top));
        if (counts != null) return;
        if (!conditionOnSurvival) return;

        rateTable.getExtinctionHermite(originAge, bufferE);
        originExtinctionCotangent(bufferE, rootExtinctionAdjoint);
        for (int i = 0; i < typeCount; i++) addExtinctionSource(originAge, i, rootExtinctionAdjoint[i]);
    }

    private void reverse(int node) {
        double[] unscaled = unscale(node, nodeAdjoint[node]);
        if (nodeAges != null && (node != getRootNodeNumber() || hasOrigin())) {
            nodeAges[node] -= generatorForm(epoch[node], age[node], nodeAdjoint[node],
                    getDensities()[node]);
        }

        switch (kind[node]) {
            case TIP:
                reverseTip(node, unscaled);
                break;
            case SAMPLED_ANCESTOR:
                reverseSampledAncestor(node, unscaled);
                break;
            default:
                reverseBirth(node, unscaled);
                break;
        }
    }

    double[][] nodeTypeProbabilities() {
        if (nodeAdjoint == null) throw new IllegalStateException("no reverse pass has run");
        double[][] densities = getDensities();
        double[] scales = scaleFactor;
        double[][] out = new double[nodeAdjoint.length][];
        int[] postorder = this.postorder;
        int operationCount = getOperationCount();
        for (int o = 0; o < operationCount; o++) {
            int node = postorder[o];
            double[] adjoint = unscale(node, nodeAdjoint[node]);
            double scale = scales[node];
            double[] row = new double[typeCount];
            for (int i = 0; i < typeCount; i++) row[i] = adjoint[i] * densities[node][i] * scale;
            out[node] = row;
        }
        return out;
    }

    private double[] unscale(int node, double[] scaledAdjoint) {
        double norm = scaleFactor[node];
        double[] value = getDensities()[node];

        double inner = 0.0;
        for (int i = 0; i < typeCount; i++) inner += scaledAdjoint[i] * value[i];

        double[] out = new double[typeCount];
        for (int i = 0; i < typeCount; i++) {
            out[i] = (scaledAdjoint[i] - inner + 1.0) / norm;
        }
        return out;
    }

    private void reverseTip(int node, double[] adjoint) {
        int type = this.type[node];
        if (type < 0) {
            reverseAmbiguousTip(node, adjoint);
            return;
        }
        int epoch = this.epoch[node];
        double age = this.age[node];

        if (isPresentDaySample(age, type)) {
            return;
        }

        double removal = treatment[epoch][type];
        double sampling = rateTable.getSamplingRate(epoch, type);
        rateTable.getExtinctionHermite(age, bufferE);

        if (counts != null) countSerialTip(type, removal, bufferE[type], 1.0);
        double factor = removal + bufferE[type] * (1.0 - removal);
        gradient[samplingIndex(epoch, type)] += adjoint[type] * factor;
        addExtinctionSource(age, type, adjoint[type] * sampling * (1.0 - removal));
        if (nodeAges != null) {
            rateTable.extinctionDerivative(bufferE, epoch, ageSlope);
            nodeAges[node] += adjoint[type] * sampling * (1.0 - removal) * ageSlope[type];
        }
    }

    private void reverseAmbiguousTip(int node, double[] adjoint) {
        int code = type[node];
        int epoch = this.epoch[node];
        double age = this.age[node];

        if (isPresentDaySample(age, code)) {
            return;
        }

        rateTable.getExtinctionHermite(age, bufferE);
        int allowed = allowedTypes(code);
        Arrays.fill(tipExtinctionSource, 0.0);
        for (int m = allowed; m != 0; m &= m - 1) {
            int i = Integer.numberOfTrailingZeros(m);
            double removal = treatment[epoch][i];
            double sampling = rateTable.getSamplingRate(epoch, i);
            double factor = removal + bufferE[i] * (1.0 - removal);
            if (counts != null) countSerialTip(i, removal, bufferE[i], adjoint[i] * factor * sampling);
            gradient[samplingIndex(epoch, i)] += adjoint[i] * factor;
            tipExtinctionSource[i] = adjoint[i] * sampling * (1.0 - removal);
        }
        addTipExtinctionSources(age, allowed, tipExtinctionSource);
        if (nodeAges != null) {
            rateTable.extinctionDerivative(bufferE, epoch, ageSlope);
            double slope = 0.0;
            for (int m = allowed; m != 0; m &= m - 1) {
                int i = Integer.numberOfTrailingZeros(m);
                slope += tipExtinctionSource[i] * ageSlope[i];
            }
            nodeAges[node] += slope;
        }
    }

    private void addTipExtinctionSources(double age, int allowed, double[] source) {
        for (int m = allowed; m != 0; m &= m - 1) {
            int i = Integer.numberOfTrailingZeros(m);
            addExtinctionSource(age, i, source[i]);
        }
    }

    private void reverseSampledAncestor(int node, double[] adjoint) {
        int type = this.type[node];
        if (type < 0) {
            reverseAmbiguousSampledAncestor(node, adjoint);
            return;
        }
        int epoch = this.epoch[node];

        double sampling = rateTable.getSamplingRate(epoch, type);
        double removal = treatment[epoch][type];
        double[] top = replayBranch(node, 0);

        gradient[samplingIndex(epoch, type)] +=
                adjoint[type] * (1.0 - removal) * top[type];

        Arrays.fill(liftedAdjoint, 0.0);
        liftedAdjoint[type] = adjoint[type] * sampling * (1.0 - removal);
        if (nodeAges != null) {
            nodeAges[node] += generatorForm(epoch, age[node], liftedAdjoint, top);
        }
        reverseBranch(node, 0, liftedAdjoint);
    }

    private void reverseAmbiguousSampledAncestor(int node, double[] adjoint) {
        int allowed = allowedTypes(type[node]);
        int epoch = this.epoch[node];
        double[] top = replayBranch(node, 0);

        Arrays.fill(liftedAdjoint, 0.0);
        for (int m = allowed; m != 0; m &= m - 1) {
            int i = Integer.numberOfTrailingZeros(m);
            double sampling = rateTable.getSamplingRate(epoch, i);
            double removal = treatment[epoch][i];
            gradient[samplingIndex(epoch, i)] += adjoint[i] * (1.0 - removal) * top[i];
            liftedAdjoint[i] = adjoint[i] * sampling * (1.0 - removal);
        }
        if (nodeAges != null) {
            nodeAges[node] += generatorForm(epoch, age[node], liftedAdjoint, top);
        }
        reverseBranch(node, 0, liftedAdjoint);
    }

    private void reverseBirth(int node, double[] adjoint) {
        int epoch = this.epoch[node];
        int childCount = this.childCount[node];
        if (childCount != 2) {
            throw new IllegalStateException("a birth event must have two children, found " + childCount);
        }

        double[] first = replayBranch(node, 0);
        double[] second = replayBranch(node, 1);
        if (counts != null) countBirthNode(epoch, adjoint, first, second);

        for (int i = 0; i < typeCount; i++) {
            gradient[birthIndex(epoch, i)] += adjoint[i] * first[i] * second[i];
        }
        if (cladogenetic) {
            for (int i = 0; i < typeCount; i++) {
                for (int j = 0; j < typeCount; j++) {
                    if (i == j) continue;
                    gradient[crossIndex(epoch, i, j)] +=
                            adjoint[i] * 0.5 * (first[i] * second[j] + first[j] * second[i]);
                }
            }
        }

        liftBirthAdjoint(epoch, adjoint, second);
        if (nodeAges != null) {
            nodeAges[node] += generatorForm(epoch, age[node], liftedAdjoint, first);
        }
        reverseBranch(node, 0, liftedAdjoint);

        liftBirthAdjoint(epoch, adjoint, first);
        if (nodeAges != null) {
            nodeAges[node] += generatorForm(epoch, age[node], liftedAdjoint, second);
        }
        reverseBranch(node, 1, liftedAdjoint);
    }

    private void liftBirthAdjoint(int epoch, double[] adjoint, double[] other) {
        for (int m = 0; m < typeCount; m++) {
            liftedAdjoint[m] = adjoint[m] * rateTable.getBirthRate(epoch, m) * other[m];
        }
        if (!cladogenetic) return;

        for (int m = 0; m < typeCount; m++) {
            double sum = 0.0;
            for (int j = 0; j < typeCount; j++) {
                if (j == m) continue;
                sum += adjoint[m] * rateTable.getCrossBirthRate(epoch, m, j) * other[j]
                        + adjoint[j] * rateTable.getCrossBirthRate(epoch, j, m) * other[j];
            }
            liftedAdjoint[m] += 0.5 * sum;
        }
    }

    private double[] replayBranch(int node, int child) {
        return replayBranch(child, this.child[node][child], childAge[node][child],
                age[node]);
    }

    private double[] replayBranch(int slot, int below, double lower, double upper) {
        double[][] ends = branchEnds[slot];
        System.arraycopy(getDensities()[below], 0, ends[0], 0, typeCount);
        propagate(below, lower, upper, ends[0], ends[1], true);
        return ends[1];
    }

    private void reverseBranch(int node, int child, double[] seed) {
        reverseBranch(this.child[node][child], childAge[node][child], age[node], seed);
    }

    private void reverseBranch(int below, double lower, double upper, double[] seed) {
        double[] stateAtLower = getDensities()[below];

        propagateAdjoint(below, lower, upper, stateAtLower, seed, adjointCurrent);

        double[] stored = new double[typeCount];
        System.arraycopy(adjointCurrent, 0, stored, 0, typeCount);
        nodeAdjoint[below] = stored;
    }

    private void flushDerivativeSources() {
        double[][] slopes = slopeSources();
        if (slopes == null) return;
        double[] transposed = new double[typeCount];
        double[] shift = new double[typeCount];
        for (int slopeRow = 0; slopeRow < slopes.length; slopeRow++) {
            double[] row = slopes[slopeRow];
            boolean any = false;
            for (int k = 0; k < typeCount && !any; k++) any = row[k] != 0.0;
            if (!any) continue;

            int node = rateTable.getSlopeNode(slopeRow);
            int epoch = rateTable.getSlopeEpoch(slopeRow);
            double[] atNode = rateTable.getExtinctionAtNode(node);
            rateTable.generatorShift(epoch, atNode, shift);
            rateTable.applyGeneratorTransposed(epoch, atNode, shift, row, transposed);
            addExtinctionAtNode(node, transposed);
            addRateDerivatives(epoch, atNode, row, 1.0);
        }
        dropSlopeSources();
    }

    private void addExtinctionSource(double age, int type, double value) {
        if (ratesWanted()) addExtinctionAtAge(age, type, value);
    }

    double[] readTranspose(double[] ages, double[][] cotangents, boolean vector, double[][] pointOut) {
        gradient = new double[gradientDimension()];
        begin(gradient, null);
        for (int r = 0; r < ages.length; r++) {
            if (vector) {
                addExtinctionAtAge(ages[r], cotangents[r]);
            } else {
                for (int t = 0; t < typeCount; t++) addExtinctionAtAge(ages[r], t, cotangents[r][t]);
            }
        }
        flushDerivativeSources();
        for (double[] row : pointOut) Arrays.fill(row, 0.0);
        double[][] point = pointSources();
        if (point != null) {
            for (int n = 0; n < point.length; n++) System.arraycopy(point[n], 0, pointOut[n], 0, typeCount);
        }
        detachSources();
        double[] out = gradient;
        gradient = null;
        return out;
    }

    private void accumulateExtinctionChannel() {
        int gridSize = rateTable.getGridSize();

        flushDerivativeSources();
        double[][] point = pointSources();
        allocateSweepBuffers();
        Arrays.fill(state, 0.0);

        for (int n = gridSize; n >= 1; n--) {
            for (int i = 0; i < typeCount; i++) {
                if (point != null) state[i] += point[n][i];
            }

            double upper = rateTable.getNodeAge(n);
            double lower = rateTable.getNodeAge(n - 1);

            double[] inner = rateTable.getBoundariesWithin(lower, upper);
            double at = upper;
            for (int b = inner.length - 1; b >= 0; b--) {
                backwardStep(at, at - inner[b]);
                at = inner[b];
            }
            backwardStep(at, at - lower);
        }

        if (point != null) {
            for (int i = 0; i < typeCount; i++) state[i] += point[0][i];
        }
        if (presentCostate == null) presentCostate = new double[typeCount];
        System.arraycopy(state, 0, presentCostate, 0, typeCount);
    }

    private double[] presentCostate;

    private void backwardStep(double upper, double h) {
        if (h <= 0.0) return;

        int dim = sweepDimension();
        int epoch = rateTable.getEpochIndex(upper - 0.5 * h);

        extinctionAt(upper, stageE0);
        extinctionAt(upper - 0.5 * h, stageEMid);
        extinctionAt(upper - h, stageE1);

        backwardDerivatives(state, stageE0, epoch, k1);
        addRateDerivatives(epoch, stageE0, state, h / 6.0);

        MultiTypeBirthDeathFlowTable.axpy(state, k1, 0.5 * h, stageY);
        backwardDerivatives(stageY, stageEMid, epoch, k2);
        addRateDerivatives(epoch, stageEMid, stageY, h / 3.0);

        MultiTypeBirthDeathFlowTable.axpy(state, k2, 0.5 * h, stageY);
        backwardDerivatives(stageY, stageEMid, epoch, k3);
        addRateDerivatives(epoch, stageEMid, stageY, h / 3.0);

        MultiTypeBirthDeathFlowTable.axpy(state, k3, h, stageY);
        backwardDerivatives(stageY, stageE1, epoch, k4);
        addRateDerivatives(epoch, stageE1, stageY, h / 6.0);

        for (int d = 0; d < dim; d++) {
            state[d] += h / 6.0 * (k1[d] + 2.0 * k2[d] + 2.0 * k3[d] + k4[d]);
        }
    }

    private void backwardDerivatives(double[] y, double[] e, int epoch, double[] out) {
        rateTable.generatorShift(epoch, e, sweepShift);
        rateTable.applyGeneratorTransposed(epoch, e, sweepShift, y, out);
    }

    private void extinctionAt(double age, double[] out) {
        rateTable.locate(age, sweepRead);
        rateTable.readExtinction(sweepRead, out);
    }

    private double[] state;
    private double[] stageY;
    private double[] k1, k2, k3, k4;
    private double[] stageE0, stageEMid, stageE1;
    private double[] sweepShift;

    private int sweepDimension() {
        return typeCount;
    }

    private void allocateSweepBuffers() {
        if (state != null) return;
        int dim = sweepDimension();
        state = new double[dim];
        stageY = new double[dim];
        k1 = new double[dim];
        k2 = new double[dim];
        k3 = new double[dim];
        k4 = new double[dim];
        stageE0 = new double[typeCount];
        stageEMid = new double[typeCount];
        stageE1 = new double[typeCount];
        sweepShift = new double[typeCount];
    }

    private double[][] epochOuter;
    private double[][] epochCombined;
    private double[][] pointSources;
    private double[][] slopeSources;
    private double[] direct;

    private final double[] pointDiagonal;
    private final double[] pointRowTimesR;
    private final double[] extinctionSource;
    private final double[] read = new double[MultiTypeBirthDeathFlowTable.READ_SIZE];
    private final double[] cellRead = new double[MultiTypeBirthDeathFlowTable.READ_SIZE];

    private static void ensure(double[][][] sources, int rows, int slopeRows, int typeCount) {
        if (fits(sources, rows, slopeRows, typeCount)) return;
        sources[0] = new double[rows][typeCount];
        sources[1] = new double[slopeRows][typeCount];
    }

    private static boolean fits(double[][][] sources, int rows, int slopeRows, int typeCount) {
        return sources[0] != null && sources[0].length == rows && sources[0][0].length == typeCount
                && sources[1].length == slopeRows;
    }

    private static void clear(double[][][] sources) {
        for (double[][] table : sources) {
            if (table == null) continue;
            for (double[] row : table) Arrays.fill(row, 0.0);
        }
    }

    private static void check(double[][][] sources, int rows, int slopeRows, int typeCount) {
        if (!fits(sources, rows, slopeRows, typeCount)) {
            throw new IllegalStateException("the shared extinction sources do not fit this channel");
        }
    }

    private void begin(double[] gradient, double[][][] shared) {
        epochOuter = null;
        epochCombined = null;
        direct = gradient;
        if (shared != null) {
            check(shared, rateTable.getGridSize() + 1, rateTable.getSlopeRowCount(), typeCount);
            pointSources = shared[0];
            slopeSources = shared[1];
        } else {
            pointSources = null;
            slopeSources = null;
        }
    }

    private void flushEpochSums(double[] gradient) {
        if (epochOuter != null) flushInto(gradient);
        epochOuter = null;
        epochCombined = null;
    }

    private void detachSources() {
        pointSources = null;
        slopeSources = null;
    }

    private void dropSlopeSources() {
        slopeSources = null;
    }

    void accumulateDense(int epoch, double age, double[][] x, double[] extinction) {
        if (counts != null) countBranch(epoch, extinction, x);
        denseSums(epoch, extinction, x);
        contractB(epoch);
        rateTable.locate(age, read);
        addExtinctionSource(read, extinctionSource);
    }

    void accumulateSlope(int epoch, double age, double[][] x, double[] slope, double[] extinction) {
        if (counts != null) countBranchSlope(epoch, slope, x);
        final int d = typeCount;
        ensureEpochSums();
        double[] combined = epochCombined[epoch];
        for (int a = 0; a < d; a++) {
            double[] row = x[a];
            double xaa = row[a];
            if (cladogenetic) {
                double[] ra = rateTable.getBRow(epoch, a);
                double rowTimesR = 0.0;
                for (int b = 0; b < d; b++) {
                    combined[a * d + b] += xaa * slope[b] + slope[a] * row[b];
                    rowTimesR += row[b] * ra[b];
                }
                pointRowTimesR[a] = rowTimesR;
            } else {
                combined[a] += 2.0 * slope[a] * xaa;
            }
            pointDiagonal[a] = xaa;
        }
        contractB(epoch);
        double[] shift = new double[d];
        double[] transposed = new double[d];
        rateTable.generatorShift(epoch, extinction, shift);
        rateTable.applyGeneratorTransposed(epoch, extinction, shift, extinctionSource, transposed);
        rateTable.locate(age, read);
        addExtinctionSource(read, transposed);
        addRateDerivatives(epoch, extinction, extinctionSource, 1.0);
    }

    protected final void scatter(int epoch, double age, double weight, double[] extinction, double[] left,
                                 double[] right) {
        rateTable.locate(age, read);
        scatter(epoch, read, weight, extinction, left, right);
    }

    void scatter(int epoch, double[] at, double weight, double[] extinction, double[] left, double[] right) {
        final int d = typeCount;
        ensureEpochSums();
        double[] outer = epochOuter[epoch];
        double[] combined = epochCombined[epoch];
        for (int a = 0; a < d; a++) {
            double la = weight * left[a];
            double ea = extinction[a];
            double laE = la * ea;
            double daa = la * right[a];
            int row = a * d;
            if (cladogenetic) {
                double[] ra = rateTable.getBRow(epoch, a);
                double dot = 0.0;
                for (int b = 0; b < d; b++) {
                    double rb = right[b];
                    outer[row + b] += la * rb;
                    combined[row + b] += daa * (extinction[b] - 1.0) + laE * rb;
                    dot += ra[b] * rb;
                }
                pointRowTimesR[a] = la * dot;
            } else {
                for (int b = 0; b < d; b++) outer[row + b] += la * right[b];
                combined[a] += daa * (ea - 1.0) + laE * right[a];
            }
            pointDiagonal[a] = daa;
        }
        contractB(epoch);
        addExtinctionSource(at, extinctionSource);
    }

    private void contractB(int epoch) {
        final int d = typeCount;
        if (!cladogenetic) {
            for (int k = 0; k < d; k++) {
                extinctionSource[k] = 2.0 * rateTable.getBirthRate(epoch, k) * pointDiagonal[k];
            }
        } else {
            for (int k = 0; k < d; k++) {
                double[] vk = rateTable.getBDiagonal(epoch, k);
                double viaDiagonal = 0.0;
                for (int i = 0; i < d; i++) viaDiagonal += vk[i] * pointDiagonal[i];
                extinctionSource[k] = viaDiagonal + pointRowTimesR[k];
            }
        }
    }

    private void addExtinctionSource(double[] at, double[] value) {
        ensureSources(at);
        MultiTypeBirthDeathFlowTable.addTransposedRead(at, value, typeCount, pointSources, slopeSources, 0);
    }

    private void ensureSources(double[] at) {
        if (pointSources == null) pointSources = new double[rateTable.getGridSize() + 1][typeCount];
        if (slopeSources == null && MultiTypeBirthDeathFlowTable.readUsesSlopeRows(at)) {
            slopeSources = new double[rateTable.getSlopeRowCount()][typeCount];
        }
    }

    private void ensureEpochSums() {
        if (epochOuter != null) return;
        int epochs = rateTable.getEpochCount();
        epochOuter = new double[epochs][typeCount * typeCount];
        epochCombined = new double[epochs][cladogenetic ? typeCount * typeCount : typeCount];
    }

    void addRate(int index, double value) {
        if (direct == null) direct = new double[gradientDimension()];
        direct[index] += value;
    }

    double[] directRates() {
        if (direct == null) direct = new double[gradientDimension()];
        return direct;
    }

    void scatterDense(int epoch, double[] extinction, double[][] x, double[] extinctionOut) {
        denseSums(epoch, extinction, x);
        contractB(epoch);
        System.arraycopy(extinctionSource, 0, extinctionOut, 0, typeCount);
    }

    private void denseSums(int epoch, double[] extinction, double[][] x) {
        final int d = typeCount;
        ensureEpochSums();
        double[] outer = epochOuter[epoch];
        double[] combined = epochCombined[epoch];
        for (int a = 0; a < d; a++) {
            double[] row = x[a];
            double daa = row[a];
            double ea = extinction[a];
            int at = a * d;
            if (cladogenetic) {
                double[] ra = rateTable.getBRow(epoch, a);
                double rowTimesR = 0.0;
                for (int b = 0; b < d; b++) {
                    double entry = row[b];
                    outer[at + b] += entry;
                    combined[at + b] += daa * (extinction[b] - 1.0) + ea * entry;
                    rowTimesR += entry * ra[b];
                }
                pointRowTimesR[a] = rowTimesR;
            } else {
                for (int b = 0; b < d; b++) outer[at + b] += row[b];
                combined[a] += daa * (ea - 1.0) + ea * daa;
            }
            pointDiagonal[a] = daa;
        }
    }

    private void addRateDerivatives(int epoch, double[] e, double[] adjointE, double weight) {
        if (counts != null) countUnobserved(epoch, e, adjointE, weight);
        final int d = typeCount;
        final int base = epoch * MultiTypeBirthDeathSerialSamplingModel.ratesPerEpoch(d, cladogenetic);
        final int migrationBase = base + 3 * d;
        final int crossBase = migrationBase + d * (d - 1);
        if (direct == null) direct = new double[gradientDimension()];
        final double[] g = direct;

        for (int a = 0; a < d; a++) {
            double w = weight * adjointE[a];
            if (w == 0.0) continue;

            double ea = e[a];
            g[base + a] += w * (ea * ea - ea);
            g[base + d + a] += w * (1.0 - ea);
            g[base + 2 * d + a] -= w * ea;

            int pair = a * (d - 1);
            if (cladogenetic) {
                double wea = w * ea;
                for (int b = 0; b < d; b++) {
                    if (b == a) continue;
                    double eb = e[b];
                    g[migrationBase + pair] += w * (eb - ea);
                    g[crossBase + pair] += wea * (eb - 1.0);
                    pair++;
                }
            } else {
                for (int b = 0; b < d; b++) {
                    if (b == a) continue;
                    g[migrationBase + pair] += w * (e[b] - ea);
                    pair++;
                }
            }
        }
    }

    void addExtinctionAtAge(double age, double[] value) {
        rateTable.locate(age, read);
        addExtinctionSource(read, value);
    }

    private void addExtinctionAtAge(double age, int type, double value) {
        rateTable.locate(age, read);
        ensureSources(read);
        MultiTypeBirthDeathFlowTable.addTransposedRead(read, value, type, pointSources, slopeSources);
    }

    private void addSources(MultiTypeBirthDeathLikelihood other) {
        double[][] point = other.pointSources;
        if (point != null) {
            for (int n = 0; n < point.length; n++) {
                for (int t = 0; t < typeCount; t++) {
                    if (point[n][t] == 0.0) continue;
                    if (pointSources == null) pointSources = new double[rateTable.getGridSize() + 1][typeCount];
                    pointSources[n][t] += point[n][t];
                }
            }
        }
        double[][] slope = other.slopeSources;
        if (slope != null) {
            if (slopeSources == null) slopeSources = new double[rateTable.getSlopeRowCount()][typeCount];
            for (int n = 0; n < slope.length; n++) {
                for (int t = 0; t < slope[n].length; t++) slopeSources[n][t] += slope[n][t];
            }
        }
    }

    void addExtinctionAtNode(int node, double[] value) {
        if (pointSources == null) pointSources = new double[rateTable.getGridSize() + 1][typeCount];
        double[] row = pointSources[node];
        for (int k = 0; k < typeCount; k++) row[k] += value[k];
    }

    void addExtinctionInCell(int cell, double theta, double[] value) {
        rateTable.locateCell(cell, theta, cellRead);
        addExtinctionSource(cellRead, value);
    }

    double[] rateGradient() {
        double[] gradient = new double[gradientDimension()];
        if (direct != null) {
            if (epochOuter == null) return direct.clone();
            flushInto(gradient);
            for (int i = 0; i < gradient.length; i++) gradient[i] += direct[i];
            return gradient;
        }
        if (epochOuter == null) return gradient;
        flushInto(gradient);
        return gradient;
    }

    private void flushInto(double[] gradient) {
        final int d = typeCount;
        for (int epoch = 0; epoch < epochOuter.length; epoch++) {
            double[] outer = epochOuter[epoch];
            double[] combined = epochCombined[epoch];
            int migrationAt = d > 1 ? migrationIndex(epoch, 0, 1) : 0;
            int crossAt = cladogenetic && d > 1 ? crossIndex(epoch, 0, 1) : 0;
            for (int a = 0; a < d; a++) {
                double diagonal = outer[a * d + a];
                gradient[birthIndex(epoch, a)] += combined[cladogenetic ? a * d + a : a];
                gradient[deathIndex(epoch, a)] -= diagonal;
                gradient[samplingIndex(epoch, a)] -= diagonal;
                for (int b = 0; b < d; b++) {
                    if (a == b) continue;
                    gradient[migrationAt++] += outer[a * d + b] - diagonal;
                    if (cladogenetic) gradient[crossAt++] += combined[a * d + b];
                }
            }
        }
    }

    boolean isEmpty() {
        return epochOuter == null && pointSources == null && slopeSources == null && direct == null;
    }

    double[][] pointSources() { return pointSources; }

    double[][] slopeSources() { return slopeSources; }
}
