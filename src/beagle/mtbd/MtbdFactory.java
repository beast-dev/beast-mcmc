/*
 * MtbdFactory.java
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
import beagle.BeagleFactory;
import beagle.BeagleFlag;
import beagle.BeagleJNIWrapper;
import beagle.basta.BastaJNIWrapper;

/**
 * @author Yucai Shao
 */
public class MtbdFactory extends BeagleFactory {

    public static final long MTBD_FLAGS = BeagleFlag.EIGEN_COMPLEX.getMask() | BeagleFlag.SCALERS_LOG.getMask()
            | BeagleFlag.PRECISION_DOUBLE.getMask();

    private static volatile boolean nativesChecked = false;

    public static BeagleMtbd loadMtbdInstance(int partialsBufferCount, int stateCount, int eigenBufferCount,
                                              int matrixBufferCount, int scaleBufferCount, int[] resourceList,
                                              long preferenceFlags, long requirementFlags) {
        synchronized (MtbdJNIImpl.LOCK) {
            loadLibraries();
            MtbdJNIImpl beagle;
            try {
                beagle = new MtbdJNIImpl(partialsBufferCount, stateCount, eigenBufferCount, matrixBufferCount,
                        scaleBufferCount, resourceList, preferenceFlags, requirementFlags);
            } catch (BeagleException e) {
                throw new RuntimeException("BEAGLE could not create an MTBD instance (" + e.getMessage()
                        + "; required flags " + BeagleFlag.toString(requirementFlags) + ")", e);
            }
            try {
                if (beagle.getDetails() == null) {
                    throw new RuntimeException("BEAGLE made no instance with the MTBD flags");
                }
                checkNatives();
            } catch (RuntimeException e) {
                try {
                    beagle.finalize();
                } catch (Throwable ignored) {
                }
                throw e;
            }
            return beagle;
        }
    }

    private static void loadLibraries() {
        BeagleJNIWrapper core = getBeagleJNIWrapper();
        if (core == null) {
            throw new RuntimeException("the BEAGLE library (hmsbeagle) could not be loaded");
        }
        if (MtbdJNIWrapper.INSTANCE == null || BastaJNIWrapper.INSTANCE == null) {
            try {
                if (BastaJNIWrapper.INSTANCE == null) BastaJNIWrapper.loadBastaLibrary();
                if (MtbdJNIWrapper.INSTANCE == null) MtbdJNIWrapper.loadMtbdLibrary();
            } catch (UnsatisfiedLinkError e) {
                throw new RuntimeException("the BEAGLE-BIT library (hmsbeagle-bit) could not be loaded: "
                        + e.getMessage(), e);
            }
        }
    }

    private static void checkNatives() {
        if (nativesChecked) return;
        try {
            MtbdJNIWrapper.INSTANCE.updateMtbdTable(-1, new int[BeagleMtbd.EXTINCTION_GRID_INT_COUNT], new double[1],
                    new int[1], new int[1], null, new int[BeagleMtbd.RATE_BUFFERS_INT_COUNT]);
        } catch (UnsatisfiedLinkError e) {
            throw new RuntimeException("the BEAGLE-BIT library (hmsbeagle-bit) predates this MTBD API: "
                    + e.getMessage(), e);
        }
        nativesChecked = true;
    }
}
