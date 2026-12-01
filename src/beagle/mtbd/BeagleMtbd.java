/*
 * BeagleMtbd.java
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

import beagle.Beagle;

/**
 * @author Yucai Shao
 */
public interface BeagleMtbd extends Beagle {

    int OP_COUNT = 11;
    int OP_AGE_COUNT = 3;
    int TREE_OP_COUNT = 9;
    int TREE_AGE_COUNT = 2;
    int TABLE_PLAN_INT_COUNT = 7;
    int RATE_BUFFERS_INT_COUNT = 5;
    int EXTINCTION_GRID_INT_COUNT = 5;

    int NODE_TIP = 0;
    int NODE_SAMPLED_ANCESTOR = 1;
    int NODE_BIRTH = 2;
    int NODE_TIP_PRESENT = 3;

    int TOP_AUTO = 0;
    int TOP_UNCONDITIONED = 3;

    int BUFFER_EXTINCTION_POINT_SOURCES = 2;
    int BUFFER_EXTINCTION_SLOPE_SOURCES = 3;
    int BUFFER_TABLE_COUNTS = 5;
    int BUFFER_ARITHMETIC = 12;
    int BUFFER_PASS_PARALLEL_MIN_OPERATIONS = 13;

    int ARITHMETIC_REFERENCE = 0;
    int ARITHMETIC_FAST = 1;

    void allocateMtbdBuffers(int forwardPartialsCount, int threadCount, int extinctionPointCapacity,
                             int tableNodeCapacity, int operationCapacity, double cellRateTime, double blockRateTime,
                             int tableReadOrder, int magnusOrder, int[] plan);

    void updateMtbdTable(int[] grid, double[] pieceAges, int[] pieceSteps, int[] pieceEpochs, double[] changeTimes,
                         int[] rates);

    void updateMtbdPartials(int[] operations, int operationCount, double[] opAges, int[] rates);

    void updateMtbdPartialsIncremental(int[] operations, int operationCount, double[] opAges, int[] trees,
                                       int treeCount, double[] treeAges, int[] nodeRows, int[] rates,
                                       double[] outTreeLogLikelihoods);

    void accumulateMtbdPartials(int[] operations, int operationCount, int[] trees, int treeCount, double[] treeAges,
                                int[] rates, double[] outTreeLogLikelihoods);

    void accumulateMtbdPartialsGrad(int[] operations, int operationCount, int[] trees, int treeCount,
                                    double[] treeAges, int[] rates, int partialAdjointBufferBase,
                                    int matrixAdjointBufferBase, double[] treeRateGradients);

    void updateMtbdFlowCellsGrad(int[] rates, int matrixAdjointBufferBase, double[] rateGradient);

    void updateMtbdExtinctionGrad(int[] rates, double[] rateGradient);

    void getMtbdBuffer(int bufferIndex, double[] out);

    void setMtbdBuffer(int bufferIndex, double[] in);
}
