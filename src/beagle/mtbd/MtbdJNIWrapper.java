/*
 * MtbdJNIWrapper.java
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

/**
 * @author Yucai Shao
 */
public class MtbdJNIWrapper {

    private static final String LIBRARY_NAME = getPlatformSpecificLibraryName();

    private MtbdJNIWrapper() { }

    public native int allocateMtbdBuffers(int instance,
                                          int extinctionPointCapacity,
                                          int tableNodeCapacity,
                                          int operationCapacity,
                                          double cellRateTime,
                                          double blockRateTime,
                                          int tableReadOrder,
                                          int magnusOrder,
                                          int[] plan);

    public native int updateMtbdTable(int instance,
                                      int[] grid,
                                      double[] pieceAges,
                                      int[] pieceSteps,
                                      int[] pieceEpochs,
                                      double[] changeTimes,
                                      int[] rates);

    public native int updateMtbdPartials(int instance,
                                         int[] operations,
                                         int operationCount,
                                         double[] opAges,
                                         int[] rates);

    public native int updateMtbdPartialsIncremental(int instance,
                                                    int[] operations,
                                                    int operationCount,
                                                    double[] opAges,
                                                    int[] trees,
                                                    int treeCount,
                                                    double[] treeAges,
                                                    int[] nodeRows,
                                                    int[] rates,
                                                    double[] outTreeLogLikelihoods);

    public native int accumulateMtbdPartials(int instance,
                                             int[] operations,
                                             int operationCount,
                                             int[] trees,
                                             int treeCount,
                                             double[] treeAges,
                                             int[] rates,
                                             double[] outTreeLogLikelihoods);

    public native int accumulateMtbdPartialsGrad(int instance,
                                                 int[] operations,
                                                 int operationCount,
                                                 int[] trees,
                                                 int treeCount,
                                                 double[] treeAges,
                                                 int[] rates,
                                                 int partialAdjointBufferBase,
                                                 int matrixAdjointBufferBase,
                                                 double[] treeRateGradients);

    public native int updateMtbdFlowCellsGrad(int instance,
                                              int[] rates,
                                              int matrixAdjointBufferBase,
                                              double[] rateGradient);

    public native int updateMtbdExtinctionGrad(int instance,
                                               int[] rates,
                                               double[] rateGradient);

    public native int getMtbdBuffer(int instance, int bufferIndex, double[] out);

    public native int setMtbdBuffer(int instance, int bufferIndex, double[] in);

    private static String getPlatformSpecificLibraryName() {
        String osName = System.getProperty("os.name").toLowerCase();
        String osArch = System.getProperty("os.arch").toLowerCase();
        if (osName.startsWith("windows")) {
            if (osArch.equals("x86") || osArch.equals("i386")) return "hmsbeagle-bit32";
            if (osArch.startsWith("amd64") || osArch.startsWith("x86_64")) return "hmsbeagle-bit64";
        }
        return "hmsbeagle-jni-bit";
    }

    public static void loadMtbdLibrary() throws UnsatisfiedLinkError {
        String path = "";
        if (System.getProperty("beagle.library.path") != null) {
            path = System.getProperty("beagle.library.path");
            if (path.length() > 0 && !path.endsWith("/")) {
                path += "/";
            }
        }
        System.loadLibrary(path + LIBRARY_NAME);
        INSTANCE = new MtbdJNIWrapper();
    }

    public static MtbdJNIWrapper INSTANCE;
}
