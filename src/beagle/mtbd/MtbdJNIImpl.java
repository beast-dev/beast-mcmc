/*
 * MtbdJNIImpl.java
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

package beagle.mtbd;

import beagle.BeagleException;
import beagle.BeagleJNIImpl;
import beagle.basta.BastaJNIWrapper;

/**
 * @author Yucai Shao
 */
public class MtbdJNIImpl extends BeagleJNIImpl implements BeagleMtbd {

    static final Object LOCK = new Object();

    private final int stateCount;
    private int extinctionPointCount, extinctionSlopeRowCount;
    private boolean finalized;

    public MtbdJNIImpl(int partialsBufferCount, int stateCount, int eigenBufferCount, int matrixBufferCount,
                       int scaleBufferCount, int[] resourceList, long preferenceFlags, long requirementFlags) {
        super(0, partialsBufferCount, 0, stateCount, 1, eigenBufferCount, matrixBufferCount, 1,
                scaleBufferCount, resourceList, preferenceFlags, requirementFlags);
        this.stateCount = stateCount;
    }

    public int getInstance() { return instance; }

    @Override
    public void finalize() throws Throwable {
        synchronized (LOCK) {
            if (finalized) return;
            finalized = true;
            super.finalize();
        }
    }

    @Override
    public void allocateMtbdBuffers(int forwardPartialsCount, int threadCount, int extinctionPointCapacity,
                                    int tableNodeCapacity, int operationCapacity, double cellRateTime,
                                    double blockRateTime, int tableReadOrder, int magnusOrder, int[] plan) {
        need(plan, TABLE_PLAN_INT_COUNT, "plan");
        int code = BastaJNIWrapper.INSTANCE.allocateCoalescentBuffers(instance, 1, 1, 4, 1, threadCount);
        if (code != 0) throw new BeagleException("allocateCoalescentBuffers", code);
        code = BastaJNIWrapper.INSTANCE.allocateCoalescentGradBuffers(instance, -forwardPartialsCount);
        if (code != 0) throw new BeagleException("allocateCoalescentGradBuffers", code);
        code = MtbdJNIWrapper.INSTANCE.allocateMtbdBuffers(instance, extinctionPointCapacity, tableNodeCapacity,
                operationCapacity, cellRateTime, blockRateTime, tableReadOrder, magnusOrder, plan);
        if (code != 0) throw new BeagleException("allocateMtbdBuffers", code);
    }

    @Override
    public void updateMtbdTable(int[] grid, double[] pieceAges, int[] pieceSteps, int[] pieceEpochs,
                                double[] changeTimes, int[] rates) {
        need(grid, EXTINCTION_GRID_INT_COUNT, "grid");
        int pieces = grid[1];
        need(pieceAges, pieces + 1, "pieceAges");
        need(pieceSteps, pieces, "pieceSteps");
        need(pieceEpochs, pieces, "pieceEpochs");
        need(rates, RATE_BUFFERS_INT_COUNT, "rates");
        if (rates[0] > 1) need(changeTimes, rates[0] - 1, "changeTimes");
        int code = MtbdJNIWrapper.INSTANCE.updateMtbdTable(instance, grid, pieceAges, pieceSteps, pieceEpochs,
                changeTimes, rates);
        if (code != 0) throw new BeagleException("updateMtbdTable", code);
        extinctionPointCount = grid[0];
        extinctionSlopeRowCount = grid[3];
    }

    @Override
    public void updateMtbdPartials(int[] operations, int operationCount, double[] opAges, int[] rates) {
        need(operations, operationCount * OP_COUNT, "operations");
        need(opAges, operationCount * OP_AGE_COUNT, "opAges");
        need(rates, RATE_BUFFERS_INT_COUNT, "rates");
        int code = MtbdJNIWrapper.INSTANCE.updateMtbdPartials(instance, operations, operationCount, opAges, rates);
        if (code != 0) throw new BeagleException("updateMtbdPartials", code);
    }

    @Override
    public void updateMtbdPartialsIncremental(int[] operations, int operationCount, double[] opAges, int[] trees,
                                              int treeCount, double[] treeAges, int[] nodeRows, int[] rates,
                                              double[] outTreeLogLikelihoods) {
        need(operations, operationCount * OP_COUNT, "operations");
        need(opAges, operationCount * OP_AGE_COUNT, "opAges");
        need(trees, treeCount * TREE_OP_COUNT, "trees");
        need(treeAges, treeCount * TREE_AGE_COUNT, "treeAges");
        int rows = 0;
        for (int t = 0; t < treeCount; t++) rows += trees[t * TREE_OP_COUNT + TREE_OP_COUNT - 1];
        need(nodeRows, rows, "nodeRows");
        need(rates, RATE_BUFFERS_INT_COUNT, "rates");
        need(outTreeLogLikelihoods, treeCount, "outTreeLogLikelihoods");
        int code = MtbdJNIWrapper.INSTANCE.updateMtbdPartialsIncremental(instance, operations, operationCount, opAges,
                trees, treeCount, treeAges, nodeRows, rates, outTreeLogLikelihoods);
        if (code != 0) throw new BeagleException("updateMtbdPartialsIncremental", code);
    }

    @Override
    public void accumulateMtbdPartials(int[] operations, int operationCount, int[] trees, int treeCount,
                                       double[] treeAges, int[] rates, double[] outTreeLogLikelihoods) {
        need(operations, operationCount * OP_COUNT, "operations");
        need(trees, treeCount * TREE_OP_COUNT, "trees");
        need(treeAges, treeCount * TREE_AGE_COUNT, "treeAges");
        need(rates, RATE_BUFFERS_INT_COUNT, "rates");
        if (outTreeLogLikelihoods != null) need(outTreeLogLikelihoods, treeCount, "outTreeLogLikelihoods");
        int code = MtbdJNIWrapper.INSTANCE.accumulateMtbdPartials(instance, operations, operationCount, trees,
                treeCount, treeAges, rates, outTreeLogLikelihoods);
        if (code != 0) throw new BeagleException("accumulateMtbdPartials", code);
    }

    @Override
    public void accumulateMtbdPartialsGrad(int[] operations, int operationCount, int[] trees, int treeCount,
                                           double[] treeAges, int[] rates, int partialAdjointBufferBase,
                                           int matrixAdjointBufferBase, double[] treeRateGradients) {
        need(operations, operationCount * OP_COUNT, "operations");
        need(trees, treeCount * TREE_OP_COUNT, "trees");
        need(treeAges, treeCount * TREE_AGE_COUNT, "treeAges");
        need(rates, RATE_BUFFERS_INT_COUNT, "rates");
        need(treeRateGradients, treeCount * rateGradientLength(rates), "treeRateGradients");
        int code = MtbdJNIWrapper.INSTANCE.accumulateMtbdPartialsGrad(instance, operations, operationCount, trees,
                treeCount, treeAges, rates, partialAdjointBufferBase, matrixAdjointBufferBase, treeRateGradients);
        if (code != 0) throw new BeagleException("accumulateMtbdPartialsGrad", code);
    }

    @Override
    public void updateMtbdFlowCellsGrad(int[] rates, int matrixAdjointBufferBase, double[] rateGradient) {
        need(rates, RATE_BUFFERS_INT_COUNT, "rates");
        need(rateGradient, rateGradientLength(rates), "rateGradient");
        int code = MtbdJNIWrapper.INSTANCE.updateMtbdFlowCellsGrad(instance, rates, matrixAdjointBufferBase,
                rateGradient);
        if (code != 0) throw new BeagleException("updateMtbdFlowCellsGrad", code);
    }

    @Override
    public void updateMtbdExtinctionGrad(int[] rates, double[] rateGradient) {
        need(rates, RATE_BUFFERS_INT_COUNT, "rates");
        need(rateGradient, rateGradientLength(rates), "rateGradient");
        int code = MtbdJNIWrapper.INSTANCE.updateMtbdExtinctionGrad(instance, rates, rateGradient);
        if (code != 0) throw new BeagleException("updateMtbdExtinctionGrad", code);
    }

    @Override
    public void getMtbdBuffer(int bufferIndex, double[] out) {
        need(out, bufferLength(bufferIndex), "out");
        int code = MtbdJNIWrapper.INSTANCE.getMtbdBuffer(instance, bufferIndex, out);
        if (code != 0) throw new BeagleException("getMtbdBuffer", code);
    }

    @Override
    public void setMtbdBuffer(int bufferIndex, double[] in) {
        need(in, bufferLength(bufferIndex), "in");
        int code = MtbdJNIWrapper.INSTANCE.setMtbdBuffer(instance, bufferIndex, in);
        if (code != 0) throw new BeagleException("setMtbdBuffer", code);
    }

    private int rateGradientLength(int[] rates) {
        int E = rates[0], d = stateCount;
        int perEpoch = 3 * d + d * (d - 1) + (rates[1] != 0 ? d * (d - 1) : 0);
        return E * perEpoch + (E + 2) * d + E - 1;
    }

    private int bufferLength(int bufferIndex) {
        switch (bufferIndex) {
            case BUFFER_EXTINCTION_POINT_SOURCES: return extinctionPointCount * stateCount;
            case BUFFER_EXTINCTION_SLOPE_SOURCES: return extinctionSlopeRowCount * stateCount;
            case BUFFER_TABLE_COUNTS: return 2;
            case BUFFER_ARITHMETIC: return 1;
            case BUFFER_PASS_PARALLEL_MIN_OPERATIONS: return 1;
            default: throw new IllegalArgumentException("no MTBD buffer " + bufferIndex);
        }
    }

    private static void need(int[] array, int length, String what) {
        if (array == null || array.length < length) {
            throw new IllegalArgumentException(what + " needs " + length + " entries, has "
                    + (array == null ? "none" : String.valueOf(array.length)));
        }
    }

    private static void need(double[] array, int length, String what) {
        if (array == null || array.length < length) {
            throw new IllegalArgumentException(what + " needs " + length + " entries, has "
                    + (array == null ? "none" : String.valueOf(array.length)));
        }
    }
}
