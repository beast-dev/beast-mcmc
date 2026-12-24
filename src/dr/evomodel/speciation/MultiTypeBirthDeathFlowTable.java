/*
 * MultiTypeBirthDeathFlowTable.java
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

import dr.evomodel.coalescent.structured.SpectralExpmAdjoint;
import dr.evomodel.continuous.ou.MatrixExponentialUtils;
import dr.evomodel.substmodel.ColtEigenSystem;
import dr.evomodel.substmodel.ComplexColtEigenSystem;
import dr.evomodel.substmodel.EigenDecomposition;

import java.util.Arrays;

/**
 * @author Yucai Shao
 */
public final class MultiTypeBirthDeathFlowTable {

    static final double DEFAULT_CELL_RATE_TIME = 0.65;
    static final double DEFAULT_BLOCK_RATE_TIME = 10.0;
    static final int DEFAULT_ORDER = 5;
    private static final double MAX_EIGENVECTOR_CONDITION = 1.0e8;
    static final int DEFAULT_MAGNUS_ORDER = 6;

    private final int d;
    private final int epochCount;
    private final double[] changeTimes;
    private final double[][] birthRate;
    private final double[][][] crossBirth;
    private final double[][] deathRate;
    private final double[][] samplingRate;
    private final double[] rhoSampling;
    private final double[][][] migration;
    private final boolean cladogenetic;

    private final double[][] totalRate;
    private final double[][][] a0;
    private final double[][][] v;
    private final double[][][] r;
    private final double[][][] diagonalOfB;

    private final int clusterThreshold;

    private final int derivatives;
    private final double maxAge;

    private final double cellRateTime;
    private final double blockRateTime;
    private final int order;
    private final int magnusOrder;
    private final boolean slopeDiagonal;

    private final int gridSize;
    private final int pieceCount;
    private final double[] pieceStart;
    private final int[] pieceCells;
    private final int[] pieceFirstNode;
    private final double[] pieceStep;
    private final int[] pieceEpoch;
    private final double[] extinctionNodeAge;

    private final Object extinctionLock = new Object();
    private double[][] e;
    private double[][] slope;
    private volatile boolean extinctionSolved;
    private volatile double[][] extinctionIntegral;

    private final Object propagatorLock = new Object();
    private static final int NOT_BUILT = 0, BUILT = 1, REFUSED = 2;
    private volatile int propagatorState = NOT_BUILT;
    private String propagatorRefusal;

    private int blockCount;
    private double[] blockStart;
    private double[] blockEnd;
    private double[] blockStep;
    private int[] blockCells;
    private int[] blockFirstNode;
    private int[] blockEpoch;

    private int nodeCount;
    private double[] nodeAge;
    private double[][] nodeE;
    private double[][] nodeSlope;
    private double[][] nodeA;
    private double[][] nodeASlope;
    private double[][][] f;
    private double[][][] g;

    private double[][] gaussAge;
    private double[][][] gaussE;
    private double[][][] gaussA;
    private double[][] omega;
    private EigenDecomposition[] eigen;
    private double[][] m;
    private double[][] mInverse;

    private final Object clusterLock = new Object();
    private final int clusterWidth;
    private double[][] clusterNodes;
    private double[][] clusterSlopes;
    private double[][] clusterStages;
    private volatile int clusterFilled = -1;
    private double[][] clusterALow, clusterAMid, clusterAHigh, clusterASlope;
    private int clusterLowNode = -1, clusterLowEpoch = -1, clusterHighNode = -1, clusterHighEpoch = -1;
    private double[] clusterEMid, clusterYIn, clusterK1, clusterK2, clusterK3, clusterK4, clusterStage;
    private double[] clusterTails, clusterBirthOperated, clusterSum;

    private final Object stemLock = new Object();
    private Object[] stemNewest;
    private Object[] stemOlder;

    private static final Object CACHE_LOCK = new Object();
    private static java.lang.ref.WeakReference<MultiTypeBirthDeathFlowTable> lastBuilt =
            new java.lang.ref.WeakReference<>(null);
    private static java.lang.ref.WeakReference<MultiTypeBirthDeathFlowTable> previousBuilt =
            new java.lang.ref.WeakReference<>(null);

    static MultiTypeBirthDeathFlowTable shared(MultiTypeBirthDeathFlowTable candidate) {
        synchronized (CACHE_LOCK) {
            MultiTypeBirthDeathFlowTable last = lastBuilt.get();
            if (last != null && last.matches(candidate)) return last;
            MultiTypeBirthDeathFlowTable previous = previousBuilt.get();
            if (previous != null && previous.matches(candidate)) {
                previousBuilt = lastBuilt;
                lastBuilt = new java.lang.ref.WeakReference<>(previous);
                return previous;
            }
            previousBuilt = lastBuilt;
            lastBuilt = new java.lang.ref.WeakReference<>(candidate);
            return candidate;
        }
    }

    private boolean matches(MultiTypeBirthDeathFlowTable other) {
        return cellRateTime == other.cellRateTime && blockRateTime == other.blockRateTime
                && order == other.order && magnusOrder == other.magnusOrder && maxAge == other.maxAge
                && Arrays.equals(pieceCells, other.pieceCells) && clusterThreshold == other.clusterThreshold
                && cladogenetic == other.cladogenetic && sameRates(other);
    }

    private boolean sameRates(MultiTypeBirthDeathFlowTable other) {
        return other == this || (other != null && d == other.d && epochCount == other.epochCount
                && Arrays.equals(changeTimes, other.changeTimes)
                && Arrays.deepEquals(birthRate, other.birthRate)
                && Arrays.deepEquals(crossBirth, other.crossBirth)
                && Arrays.deepEquals(deathRate, other.deathRate)
                && Arrays.deepEquals(samplingRate, other.samplingRate)
                && Arrays.equals(rhoSampling, other.rhoSampling)
                && Arrays.deepEquals(migration, other.migration));
    }

    MultiTypeBirthDeathFlowTable(double[][] birthRate, double[][][] crossBirth, double[][] deathRate,
                                 double[][] samplingRate, double[] rhoSampling, double[][][] migration,
                                 double[] changeTimes, double maxAge, int[] cells, int clusterThreshold,
                                 double cellRateTime, double blockRateTime, int order, int magnusOrder) {
        this.epochCount = birthRate.length;
        this.d = birthRate[0].length;
        this.changeTimes = changeTimes == null ? new double[0] : changeTimes;

        if (this.changeTimes.length != epochCount - 1) {
            throw new IllegalArgumentException("expected " + (epochCount - 1)
                    + " change times for " + epochCount + " epochs, got " + this.changeTimes.length);
        }

        this.birthRate = birthRate;
        this.deathRate = deathRate;
        this.samplingRate = samplingRate;
        this.rhoSampling = rhoSampling;
        this.migration = migration;

        this.crossBirth = crossBirth != null ? crossBirth : new double[epochCount][d][d];
        this.cladogenetic = crossBirth != null;

        this.totalRate = new double[epochCount][d];
        this.a0 = new double[epochCount][d][d];
        this.v = new double[epochCount][d][d];
        this.r = new double[epochCount][d][d];
        this.diagonalOfB = new double[epochCount][d][d];

        for (int e = 0; e < epochCount; e++) {
            buildEpoch(e);
        }
        this.clusterThreshold = clusterThreshold;
        this.clusterWidth = clusterThreshold * d;

        if (!(cellRateTime > 0.0) || !(blockRateTime >= cellRateTime)) {
            throw new IllegalArgumentException(
                    "flow cell and block rate-time products must satisfy 0 < cell <= block");
        }
        if (order != 3 && order != 5) throw new IllegalArgumentException("flow read order must be 3 or 5");
        this.cellRateTime = cellRateTime;
        this.blockRateTime = blockRateTime;
        this.order = order;
        if (magnusOrder != 4 && magnusOrder != 6) {
            throw new IllegalArgumentException("flow Magnus order must be 4 or 6");
        }
        this.magnusOrder = magnusOrder;
        this.derivatives = order == 5 ? 2 : 1;
        this.slopeDiagonal = !cladogenetic;
        this.maxAge = maxAge;

        double[] bounds = pieceBounds(this.changeTimes, maxAge);
        this.pieceCount = bounds.length - 1;
        if (cells == null || cells.length != pieceCount) {
            throw new IllegalArgumentException("the extinction grid needs step counts for " + pieceCount
                    + " epoch pieces below maxAge " + maxAge + ", got " + (cells == null ? 0 : cells.length));
        }
        this.pieceStart = bounds;
        this.pieceCells = cells.clone();
        this.pieceFirstNode = new int[pieceCount + 1];
        this.pieceStep = new double[pieceCount];
        this.pieceEpoch = new int[pieceCount];
        long total = 0;
        for (int k = 0; k < pieceCount; k++) {
            if (pieceCells[k] < 1) throw new IllegalArgumentException("every epoch piece needs at least one step");
            pieceFirstNode[k] = (int) total;
            total += pieceCells[k];
            if (total > Integer.MAX_VALUE - 2L * pieceCount) {
                throw new IllegalArgumentException("the extinction grid has too many steps");
            }
            pieceStep[k] = (bounds[k + 1] - bounds[k]) / pieceCells[k];
            pieceEpoch[k] = getEpochIndex(0.5 * (bounds[k] + bounds[k + 1]));
        }
        this.gridSize = (int) total;
        pieceFirstNode[pieceCount] = gridSize;

        this.extinctionNodeAge = new double[gridSize + 1];
        for (int k = 0; k < pieceCount; k++) {
            int top = k == pieceCount - 1 ? pieceCells[k] : pieceCells[k] - 1;
            for (int m = 0; m <= top; m++) extinctionNodeAge[pieceFirstNode[k] + m] = bounds[k] + m * pieceStep[k];
        }
    }

    private void buildEpoch(int e) {
        for (int i = 0; i < d; i++) {
            totalRate[e][i] = totalRateOf(birthRate, crossBirth, deathRate, samplingRate, migration, e, i);
        }

        for (int i = 0; i < d; i++) {
            for (int j = 0; j < d; j++) {
                a0[e][i][j] = (i == j) ? -totalRate[e][i] : migration[e][i][j];
            }
        }

        for (int k = 0; k < d; k++) {
            for (int i = 0; i < d; i++) {
                v[e][k][i] = (i == k) ? birthRate[e][k] : crossBirth[e][i][k];
                r[e][k][i] = (i == k) ? birthRate[e][k] : crossBirth[e][k][i];
                diagonalOfB[e][i][k] = v[e][k][i];
            }
        }
    }

    private static double totalRateOf(double[][] birthRate, double[][][] crossBirth, double[][] deathRate,
                                      double[][] samplingRate, double[][][] migration, int e, int i) {
        int types = birthRate[e].length;
        double outward = 0.0;
        double cross = 0.0;
        for (int j = 0; j < types; j++) {
            if (i != j) {
                outward += migration[e][i][j];
                if (crossBirth != null) cross += crossBirth[e][i][j];
            }
        }
        return birthRate[e][i] + cross + deathRate[e][i] + samplingRate[e][i] + outward;
    }

    static double maxTotalRate(double[][] birthRate, double[][][] crossBirth, double[][] deathRate,
                               double[][] samplingRate, double[][][] migration) {
        double max = 0.0;
        for (int e = 0; e < birthRate.length; e++) {
            for (int i = 0; i < birthRate[e].length; i++) {
                double total = totalRateOf(birthRate, crossBirth, deathRate, samplingRate, migration, e, i);
                if (total > max) max = total;
            }
        }
        return max;
    }

    private double shiftAt(int epoch, double[] w, int m) {
        if (!cladogenetic) return 0.0 + w[m] * birthRate[epoch][m];
        double[] row = diagonalOfB[epoch][m];
        double sum = 0.0;
        for (int k = 0; k < d; k++) sum += w[k] * row[k];
        return sum;
    }

    private static double diagonal(double scaledA0, double wi, double rii, double shift) {
        return (scaledA0 + wi * rii) + shift;
    }

    void generatorShift(int epoch, double[] e, double[] shift) {
        for (int m = 0; m < d; m++) shift[m] = shiftAt(epoch, e, m);
    }

    double generatorDiagonal(int epoch, double[] e, int i) {
        return diagonal(a0[epoch][i][i], e[i], r[epoch][i][i], shiftAt(epoch, e, i));
    }

    void applyGenerator(int epoch, double[] e, double[] shift, double[] x, double[] out) {
        if (cladogenetic) {
            productByEntries(epoch, e, shift, x, out);
        } else {
            productAnagenetic(epoch, e, x, out);
        }
    }

    void applyGeneratorTransposed(int epoch, double[] e, double[] shift, double[] u, double[] out) {
        Arrays.fill(out, 0, d, 0.0);
        if (cladogenetic) {
            transposedProductByEntries(epoch, e, shift, u, out);
        } else {
            transposedProductAnagenetic(epoch, e, u, out);
        }
    }

    private void productAnagenetic(int epoch, double[] e, double[] x, double[] out) {
        double[][] a = a0[epoch];
        for (int i = 0; i < d; i++) {
            double[] row = a[i];
            double s = 0.0;
            for (int j = 0; j < d; j++) s += row[j] * x[j];
            out[i] = s;
        }
        double[] birth = birthRate[epoch];
        for (int i = 0; i < d; i++) out[i] += 2.0 * birth[i] * e[i] * x[i];
    }

    private void productByEntries(int epoch, double[] e, double[] shift, double[] x, double[] out) {
        double[][] a = a0[epoch];
        double[][] rs = r[epoch];
        for (int i = 0; i < d; i++) {
            double[] row = a[i];
            double[] ri = rs[i];
            double ei = e[i];
            double entry = diagonal(row[i], ei, ri[i], shift[i]);
            double sum = 0.0;
            for (int j = 0; j < d; j++) sum += (j == i ? entry : row[j] + ei * ri[j]) * x[j];
            out[i] = sum;
        }
    }

    private void transposedProductAnagenetic(int epoch, double[] e, double[] u, double[] out) {
        double[][] a = a0[epoch];
        for (int j = 0; j < d; j++) {
            double uj = u[j];
            if (uj == 0.0) continue;
            double[] row = a[j];
            for (int i = 0; i < d; i++) out[i] += row[i] * uj;
        }
        double[] birth = birthRate[epoch];
        for (int i = 0; i < d; i++) out[i] += 2.0 * birth[i] * e[i] * u[i];
    }

    private void transposedProductByEntries(int epoch, double[] e, double[] shift, double[] u, double[] out) {
        double[][] a = a0[epoch];
        double[][] rs = r[epoch];
        for (int j = 0; j < d; j++) {
            double uj = u[j];
            if (uj == 0.0) continue;
            double[] row = a[j];
            double[] rj = rs[j];
            double ej = e[j];
            double entry = diagonal(row[j], ej, rj[j], shift[j]);
            for (int i = 0; i < d; i++) out[i] += (i == j ? entry : row[i] + ej * rj[i]) * uj;
        }
    }

    void buildGenerator(int epoch, double scale, double[] w, double[][] out) {
        buildGenerators(epoch, scale, w, out, null, null);
    }

    void buildGenerators(int epoch, double scale, double[] wFirst, double[][] first, double[] wSecond,
                         double[][] second) {
        double[][] a = a0[epoch];
        double[][] rs = r[epoch];
        for (int i = 0; i < d; i++) {
            double[] a0Row = a[i];
            double[] rRow = rs[i];
            double[] rowFirst = first[i];
            double wf = wFirst[i];
            double scaledDiagonal = scale * a0Row[i];
            if (second == null) {
                if (cladogenetic) {
                    for (int j = 0; j < d; j++) rowFirst[j] = scale * a0Row[j] + wf * rRow[j];
                } else {
                    for (int j = 0; j < d; j++) rowFirst[j] = scale * a0Row[j];
                }
                rowFirst[i] = diagonal(scaledDiagonal, wf, rRow[i], shiftAt(epoch, wFirst, i));
                continue;
            }
            double[] rowSecond = second[i];
            double ws = wSecond[i];
            if (cladogenetic) {
                for (int j = 0; j < d; j++) {
                    double scaled = scale * a0Row[j];
                    double rj = rRow[j];
                    rowFirst[j] = scaled + wf * rj;
                    rowSecond[j] = scaled + ws * rj;
                }
            } else {
                for (int j = 0; j < d; j++) {
                    double scaled = scale * a0Row[j];
                    rowFirst[j] = scaled;
                    rowSecond[j] = scaled;
                }
            }
            rowFirst[i] = diagonal(scaledDiagonal, wf, rRow[i], shiftAt(epoch, wFirst, i));
            rowSecond[i] = diagonal(scaledDiagonal, ws, rRow[i], shiftAt(epoch, wSecond, i));
        }
    }

    int getEpochIndex(double age) {
        for (int e = 0; e < changeTimes.length; e++) {
            if (age < changeTimes[e]) return e;
        }
        return epochCount - 1;
    }

    double[] getBoundariesWithin(double lower, double upper) {
        return boundariesWithin(changeTimes, lower, upper);
    }

    int getTypeCount() { return d; }

    int getEpochCount() { return epochCount; }

    double[] getChangeTimes() { return changeTimes.clone(); }

    double getBirthRate(int epoch, int type) { return birthRate[epoch][type]; }

    double getDeathRate(int epoch, int type) { return deathRate[epoch][type]; }

    double getSamplingRate(int epoch, int type) { return samplingRate[epoch][type]; }

    double getRhoSampling(int type) { return rhoSampling[type]; }

    double getMigrationRate(int epoch, int from, int to) { return migration[epoch][from][to]; }

    double getTotalRate(int epoch, int type) { return totalRate[epoch][type]; }

    double[][] getA0(int epoch) { return a0[epoch]; }

    private double[][] getCrossBirthMatrix(int epoch) { return crossBirth[epoch]; }

    private double[] getBirthRates(int epoch) { return birthRate[epoch]; }

    double getCrossBirthRate(int epoch, int from, int to) { return crossBirth[epoch][from][to]; }

    private double[] getCrossBirthRow(int epoch, int from) { return crossBirth[epoch][from]; }

    private double[] getMigrationRow(int epoch, int from) { return migration[epoch][from]; }

    double birthPairRate(int epoch, int parent, int first, int second) {
        if (first == parent && second == parent) return birthRate[epoch][parent];
        if (first == parent) return 0.5 * crossBirth[epoch][parent][second];
        if (second == parent) return 0.5 * crossBirth[epoch][parent][first];
        return 0.0;
    }

    double[] getBDiagonal(int epoch, int k) { return v[epoch][k]; }

    double[] getBRow(int epoch, int k) { return r[epoch][k]; }

    boolean isCladogenetic() { return cladogenetic; }

    double getMaxTotalRate() {
        double max = 0.0;
        for (int e = 0; e < epochCount; e++) {
            for (int i = 0; i < d; i++) {
                if (totalRate[e][i] > max) max = totalRate[e][i];
            }
        }
        return max;
    }

    static double[] pieceBounds(double[] changeTimes, double maxAge) {
        double[] inner = boundariesWithin(changeTimes, 0.0, maxAge);
        if (inner.length == 0) return new double[]{0.0, maxAge};
        inner = inner.clone();
        Arrays.sort(inner);
        int distinct = 0;
        for (int k = 0; k < inner.length; k++) {
            if (distinct == 0 || inner[k] != inner[distinct - 1]) inner[distinct++] = inner[k];
        }
        double[] out = new double[distinct + 2];
        System.arraycopy(inner, 0, out, 1, distinct);
        out[distinct + 1] = maxAge;
        return out;
    }

    private static double[] boundariesWithin(double[] changeTimes, double lower, double upper) {
        int n = 0;
        for (double t : changeTimes) if (t > lower && t < upper) n++;
        double[] out = new double[n];
        int at = 0;
        for (double t : changeTimes) if (t > lower && t < upper) out[at++] = t;
        return out;
    }

    static double[] pieceFractions(double[] changeTimes, double maxAge) {
        double[] bounds = pieceBounds(changeTimes, maxAge);
        double[] out = new double[bounds.length - 1];
        if (out.length == 1) {
            out[0] = 1.0;
            return out;
        }
        for (int k = 0; k < out.length; k++) out[k] = (bounds[k + 1] - bounds[k]) / maxAge;
        return out;
    }

    private static double[] fractionsForPieces(double[] reference, int pieces) {
        if (pieces < 1) throw new IllegalArgumentException("at least one epoch piece");
        if (pieces == reference.length) return reference;
        double[] out = new double[pieces];
        if (pieces < reference.length) {
            System.arraycopy(reference, 0, out, 0, pieces - 1);
            double rest = 0.0;
            for (int k = pieces - 1; k < reference.length; k++) rest += reference[k];
            out[pieces - 1] = rest;
        } else {
            int keep = reference.length - 1;
            System.arraycopy(reference, 0, out, 0, keep);
            double share = reference[keep] / (pieces - keep);
            for (int k = keep; k < pieces; k++) out[k] = share;
        }
        return out;
    }

    static final double STEP_LIMIT = 2.0;

    static int[] cellsForState(int total, double[] reference, double[] current) {
        if (current.length == 1) return new int[]{total};
        int[] frozen = shareCells(total, fractionsForPieces(reference, current.length));
        for (int k = 0; k < current.length; k++) {
            if (total * current[k] > STEP_LIMIT * frozen[k]) return shareCells(total, current);
        }
        return frozen;
    }

    private static int[] shareCells(int total, double[] fractions) {
        if (total < 1) throw new IllegalArgumentException("the extinction grid needs at least one step");
        if (fractions.length == 1) return new int[]{total};
        int[] out = new int[fractions.length];
        for (int k = 0; k < fractions.length; k++) {
            double share = total * fractions[k];
            double cells = Math.ceil(share - 1.0e-9 * share);
            out[k] = cells < 1.0 ? 1 : (int) Math.min(cells, (double) Integer.MAX_VALUE);
        }
        return out;
    }

    private void ensureExtinction() {
        if (extinctionSolved) return;
        synchronized (extinctionLock) {
            if (extinctionSolved) return;
            e = new double[gridSize + 1][d];
            slope = new double[gridSize + pieceCount][d];
            integrate();
            outerSlopes();
            extinctionSolved = true;
        }
    }

    private void integrate() {
        double[] state = new double[d];
        for (int t = 0; t < d; t++) {
            state[t] = 1.0 - getRhoSampling(t);
        }
        store(0, state);

        double[][] stages = new double[RK4_ROWS][d];
        for (int k = 0; k < pieceCount; k++) {
            for (int n = pieceFirstNode[k]; n < pieceFirstNode[k + 1]; n++) {
                if (rungeKutta(state, extinctionNodeAge[n], extinctionNodeAge[n + 1], stages) == pieceEpoch[k]) {
                    System.arraycopy(stages[0], 0, slope[n], 0, d);
                } else {
                    extinctionDerivative(e[n], pieceEpoch[k], slope[n]);
                }
                store(n + 1, state);
            }
        }
    }

    private void outerSlopes() {
        extinctionDerivative(e[gridSize], pieceEpoch[pieceCount - 1], slope[gridSize]);
        for (int k = 0; k < pieceCount - 1; k++) {
            extinctionDerivative(e[pieceFirstNode[k + 1]], pieceEpoch[k], slope[gridSize + 1 + k]);
        }
    }

    void refreshSlopes() {
        ensureExtinction();
        for (int k = 0; k < pieceCount; k++) {
            int top = k == pieceCount - 1 ? gridSize : pieceFirstNode[k + 1] - 1;
            for (int n = pieceFirstNode[k]; n <= top; n++) extinctionDerivative(e[n], pieceEpoch[k], slope[n]);
            if (k < pieceCount - 1) {
                extinctionDerivative(e[pieceFirstNode[k + 1]], pieceEpoch[k], slope[gridSize + 1 + k]);
            }
        }
        extinctionIntegral = null;
    }

    private static final int RK4_ROWS = 5;

    private int rungeKutta(double[] state, double from, double to, double[][] stages) {
        double h = to - from;
        if (h <= 0.0) return -1;
        int epoch = getEpochIndex(0.5 * (from + to));

        int dim = state.length;
        double[] k1 = stages[0], k2 = stages[1], k3 = stages[2], k4 = stages[3], tmp = stages[4];

        extinctionDerivative(state, epoch, k1);
        axpy(state, k1, 0.5 * h, tmp); extinctionDerivative(tmp, epoch, k2);
        axpy(state, k2, 0.5 * h, tmp); extinctionDerivative(tmp, epoch, k3);
        axpy(state, k3, h, tmp);       extinctionDerivative(tmp, epoch, k4);

        for (int i = 0; i < dim; i++) {
            state[i] += h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        }
        return epoch;
    }

    void extinctionDerivative(double[] e, int epoch, double[] out) {
        final boolean cladogenetic = isCladogenetic();
        for (int a = 0; a < d; a++) {
            double ea = e[a];
            double v = getDeathRate(epoch, a)
                    - getTotalRate(epoch, a) * ea
                    + getBirthRate(epoch, a) * ea * ea;
            double[] m = getMigrationRow(epoch, a);
            if (cladogenetic) {
                double[] c = getCrossBirthRow(epoch, a);
                for (int b = 0; b < d; b++) {
                    if (a != b) v += m[b] * e[b] + c[b] * ea * e[b];
                }
            } else {
                for (int b = 0; b < d; b++) {
                    if (a != b) v += m[b] * e[b];
                }
            }
            out[a] = v;
        }
    }

    static void axpy(double[] base, double[] delta, double scale, double[] out) {
        for (int i = 0; i < base.length; i++) out[i] = base[i] + scale * delta[i];
    }

    private void store(int node, double[] state) {
        System.arraycopy(state, 0, e[node], 0, d);
    }

    static final int READ_SIZE = 10;
    private static final int READ_H00 = 0, READ_H01 = 1, READ_H10 = 2, READ_H11 = 3, READ_STEP = 4, READ_THETA = 5;
    private static final int READ_NODE = 6, READ_SLOPE_LOW = 7, READ_SLOPE_HIGH = 8, READ_INTERIOR = 9;

    private int pieceOf(double age) {
        if (pieceCount == 1) return 0;
        int low = 0, high = pieceCount - 1;
        while (low < high) {
            int middle = (low + high + 1) >>> 1;
            if (pieceStart[middle] <= age) low = middle; else high = middle - 1;
        }
        return low;
    }

    private int upperSlopeRow(int piece, int node) {
        return piece < pieceCount - 1 && node == pieceFirstNode[piece + 1] ? gridSize + 1 + piece : node;
    }

    private static void hermiteWeights(double theta, double[] out) {
        double t2 = theta * theta;
        double t3 = t2 * theta;
        out[0] = h00(t2, t3);
        out[1] = h01(t2, t3);
        out[2] = h10(theta, t2, t3);
        out[3] = h11(t2, t3);
    }

    private static double h00(double t2, double t3) { return 2.0 * t3 - 3.0 * t2 + 1.0; }

    private static double h01(double t2, double t3) { return -2.0 * t3 + 3.0 * t2; }

    private static double h10(double theta, double t2, double t3) { return t3 - 2.0 * t2 + theta; }

    private static double h11(double t2, double t3) { return t3 - t2; }

    private static void readHermite(double[] at, double[][] nodes, double[][] slopes, int offset, int count,
                                    double[] out) {
        int node = (int) at[READ_NODE];
        if (at[READ_INTERIOR] == 0.0) {
            System.arraycopy(nodes[node], offset, out, 0, count);
            return;
        }
        double h00 = at[READ_H00], h01 = at[READ_H01], h10 = at[READ_H10], h11 = at[READ_H11], step = at[READ_STEP];
        double[] low = nodes[node], high = nodes[node + 1];
        double[] slopeLow = slopes[(int) at[READ_SLOPE_LOW]], slopeHigh = slopes[(int) at[READ_SLOPE_HIGH]];
        for (int c = 0; c < count; c++) {
            int o = offset + c;
            out[c] = h00 * low[o] + h01 * high[o] + step * (h10 * slopeLow[o] + h11 * slopeHigh[o]);
        }
    }

    static void addTransposedRead(double[] at, double[] values, int count, double[][] point, double[][] slope,
                                  int offset) {
        int node = (int) at[READ_NODE];
        if (at[READ_INTERIOR] == 0.0) {
            double[] row = point[node];
            for (int c = 0; c < count; c++) row[offset + c] += values[c];
            return;
        }
        double h00 = at[READ_H00], h01 = at[READ_H01], step = at[READ_STEP];
        double lowScale = step * at[READ_H10], highScale = step * at[READ_H11];
        double[] low = point[node], high = point[node + 1];
        double[] slopeLow = lowScale == 0.0 ? null : slope[(int) at[READ_SLOPE_LOW]];
        double[] slopeHigh = highScale == 0.0 ? null : slope[(int) at[READ_SLOPE_HIGH]];
        for (int c = 0; c < count; c++) {
            int o = offset + c;
            double v = values[c];
            low[o] += h00 * v;
            high[o] += h01 * v;
            if (slopeLow != null) slopeLow[o] += lowScale * v;
            if (slopeHigh != null) slopeHigh[o] += highScale * v;
        }
    }

    static void addTransposedRead(double[] at, double value, int column, double[][] point, double[][] slope) {
        int node = (int) at[READ_NODE];
        if (at[READ_INTERIOR] == 0.0) {
            point[node][column] += value;
            return;
        }
        double step = at[READ_STEP];
        double lowScale = step * at[READ_H10], highScale = step * at[READ_H11];
        point[node][column] += at[READ_H00] * value;
        point[node + 1][column] += at[READ_H01] * value;
        if (lowScale != 0.0) slope[(int) at[READ_SLOPE_LOW]][column] += lowScale * value;
        if (highScale != 0.0) slope[(int) at[READ_SLOPE_HIGH]][column] += highScale * value;
    }

    static boolean readUsesSlopeRows(double[] at) {
        return at[READ_INTERIOR] != 0.0
                && (at[READ_STEP] * at[READ_H10] != 0.0 || at[READ_STEP] * at[READ_H11] != 0.0);
    }

    void readExtinction(double[] at, double[] out) {
        ensureExtinction();
        readHermite(at, e, slope, 0, d, out);
    }

    void getExtinctionHermite(double age, double[] out) {
        double[] at = new double[READ_SIZE];
        locate(age, at);
        readExtinction(at, out);
    }

    void getExtinctionIntegral(double from, double to, double[] out) {
        double[][] cumulative = cumulativeIntegral();
        Arrays.fill(out, 0, d, 0.0);
        addIntegralTo(cumulative, to, 1.0, out);
        addIntegralTo(cumulative, from, -1.0, out);
    }

    private double[][] cumulativeIntegral() {
        ensureExtinction();
        double[][] cumulative = extinctionIntegral;
        if (cumulative != null) return cumulative;
        synchronized (extinctionLock) {
            if (extinctionIntegral != null) return extinctionIntegral;
            cumulative = new double[gridSize + 1][d];
            for (int k = 0; k < pieceCount; k++) {
                double h = pieceStep[k];
                for (int n = pieceFirstNode[k]; n < pieceFirstNode[k + 1]; n++) {
                    double[] low = e[n], high = e[n + 1];
                    double[] slopeLow = slope[n], slopeHigh = slope[upperSlopeRow(k, n + 1)];
                    for (int t = 0; t < d; t++) {
                        cumulative[n + 1][t] = cumulative[n][t]
                                + h * (0.5 * (low[t] + high[t]) + h * (slopeLow[t] - slopeHigh[t]) / 12.0);
                    }
                }
            }
            extinctionIntegral = cumulative;
            return cumulative;
        }
    }

    private void addIntegralTo(double[][] cumulative, double age, double sign, double[] out) {
        double[] at = new double[READ_SIZE];
        locate(age, at);
        int n = (int) at[READ_NODE];
        boolean interior = at[READ_INTERIOR] != 0.0;
        if (!interior && n == 0) {
            for (int t = 0; t < d; t++) out[t] += sign * (age * e[0][t]);
            return;
        }
        if (!interior) {
            for (int t = 0; t < d; t++) {
                out[t] += sign * (cumulative[gridSize][t] + (age - maxAge) * e[gridSize][t]);
            }
            return;
        }
        double h = at[READ_STEP];
        double theta = at[READ_THETA];
        double t2 = theta * theta, t3 = t2 * theta, t4 = t3 * theta;
        double a00 = theta - t3 + 0.5 * t4;
        double a01 = t3 - 0.5 * t4;
        double a10 = 0.5 * t2 - 2.0 * t3 / 3.0 + 0.25 * t4;
        double a11 = 0.25 * t4 - t3 / 3.0;
        double[] low = e[n], high = e[n + 1];
        double[] slopeLow = slope[(int) at[READ_SLOPE_LOW]], slopeHigh = slope[(int) at[READ_SLOPE_HIGH]];
        for (int t = 0; t < d; t++) {
            out[t] += sign * (cumulative[n][t]
                    + h * (a00 * low[t] + a01 * high[t] + h * (a10 * slopeLow[t] + a11 * slopeHigh[t])));
        }
    }

    private double getCellStep(int n) { return pieceStep[pieceOfNode(n)]; }

    private int getCellEpoch(int n) { return pieceEpoch[pieceOfNode(n)]; }

    private int getUpperSlopeRow(int n) { return upperSlopeRow(pieceOfNode(n), n + 1); }

    void readCell(int n, double theta, double[] out) {
        double[] at = new double[READ_SIZE];
        locateCell(n, theta, at);
        readExtinction(at, out);
    }

    void locate(double age, double[] out) {
        int k = pieceOf(age);
        double x = (age - pieceStart[k]) / pieceStep[k];
        if (x <= 0.0 && k == 0) { out[READ_INTERIOR] = 0.0; out[READ_NODE] = 0; return; }
        int cells = pieceCells[k];
        if (x >= cells && k == pieceCount - 1) { out[READ_INTERIOR] = 0.0; out[READ_NODE] = gridSize; return; }
        int lower = (int) Math.floor(x);
        if (lower >= cells) lower = cells - 1;
        int n = pieceFirstNode[k] + lower;
        out[READ_INTERIOR] = 1.0;
        out[READ_NODE] = n;
        out[READ_STEP] = pieceStep[k];
        out[READ_THETA] = x - lower;
        hermiteWeights(out[READ_THETA], out);
        out[READ_SLOPE_LOW] = n;
        out[READ_SLOPE_HIGH] = upperSlopeRow(k, n + 1);
    }

    void locateCell(int cell, double theta, double[] out) {
        out[READ_INTERIOR] = 1.0;
        out[READ_NODE] = cell;
        out[READ_STEP] = getCellStep(cell);
        out[READ_THETA] = theta;
        hermiteWeights(theta, out);
        out[READ_SLOPE_LOW] = cell;
        out[READ_SLOPE_HIGH] = getUpperSlopeRow(cell);
    }

    double getMaxAge() { return maxAge; }

    int getGridSize() { return gridSize; }

    int[] getPieceCells() { return pieceCells.clone(); }

    double getNodeAge(int n) { return extinctionNodeAge[n]; }

    private boolean isPieceBoundary(int node) {
        return pieceCount > 1 && node > 0 && node < gridSize && pieceFirstNode[pieceOfNode(node)] == node;
    }

    private int pieceOfNode(int n) {
        if (pieceCount == 1) return 0;
        int low = 0, high = pieceCount - 1;
        while (low < high) {
            int middle = (low + high + 1) >>> 1;
            if (pieceFirstNode[middle] <= n) low = middle; else high = middle - 1;
        }
        return low;
    }

    int getSlopeRowCount() { return gridSize + pieceCount; }

    int getSlopeNode(int row) { return row <= gridSize ? row : pieceFirstNode[row - gridSize]; }

    int getSlopeEpoch(int row) {
        return row <= gridSize ? pieceEpoch[pieceOfNode(row)] : pieceEpoch[row - gridSize - 1];
    }

    boolean sameGrid(MultiTypeBirthDeathFlowTable other) {
        return other.maxAge == maxAge && Arrays.equals(other.pieceCells, pieceCells)
                && Arrays.equals(other.pieceStart, pieceStart);
    }

    double[] getExtinctionAtNode(int n) {
        ensureExtinction();
        return e[n];
    }

    void buildPropagators() {
        if (propagatorState == BUILT) return;
        synchronized (propagatorLock) {
            if (propagatorState == REFUSED) throw new ArithmeticException(propagatorRefusal);
            if (propagatorState == BUILT) return;
            try {
                layOutBlocks();
                build();
            } catch (ArithmeticException refused) {
                propagatorRefusal = refused.getMessage();
                propagatorState = REFUSED;
                throw refused;
            }
            propagatorState = BUILT;
        }
    }

    boolean hasPropagators() {
        return propagatorState == BUILT;
    }

    private void layOutBlocks() {
        double sigma = getMaxTotalRate();
        if (!(sigma > 0.0) || Double.isInfinite(sigma)) throw new ArithmeticException("rates are not finite");
        double cellLength = cellRateTime / sigma;
        double blockLength = blockRateTime / sigma;

        double[] changes = getBoundariesWithin(0.0, maxAge);
        double bound = nodeBound(changes, maxAge, cellLength, blockLength);
        if (!withinTableBudget(bound, d)) throw new ArithmeticException(refusal(bound, sigma, maxAge, d));
        ensureExtinction();
        int blocks = 0;
        double[] segmentStart = new double[changes.length + 1];
        double[] segmentEnd = new double[changes.length + 1];
        int[] segmentBlocks = new int[changes.length + 1];
        for (int s = 0; s <= changes.length; s++) {
            segmentStart[s] = s == 0 ? 0.0 : changes[s - 1];
            segmentEnd[s] = s == changes.length ? maxAge : changes[s];
            segmentBlocks[s] = Math.max(1, (int) Math.ceil((segmentEnd[s] - segmentStart[s]) / blockLength));
            blocks += segmentBlocks[s];
        }

        blockCount = blocks;
        blockStart = new double[blocks];
        blockEnd = new double[blocks];
        blockStep = new double[blocks];
        blockCells = new int[blocks];
        blockFirstNode = new int[blocks];
        blockEpoch = new int[blocks];
        int b = 0;
        int nodes = 0;
        for (int s = 0; s <= changes.length; s++) {
            double width = (segmentEnd[s] - segmentStart[s]) / segmentBlocks[s];
            for (int k = 0; k < segmentBlocks[s]; k++) {
                blockStart[b] = segmentStart[s] + k * width;
                blockEnd[b] = k == segmentBlocks[s] - 1 ? segmentEnd[s] : segmentStart[s] + (k + 1) * width;
                double length = blockEnd[b] - blockStart[b];
                blockEpoch[b] = getEpochIndex(0.5 * (blockStart[b] + blockEnd[b]));
                blockCells[b] = Math.max(1, (int) Math.ceil(length / cellLength));
                blockStep[b] = length / blockCells[b];
                blockFirstNode[b] = nodes;
                long next = (long) nodes + blockCells[b] + 1;
                if (next > bound) {
                    throw new IllegalStateException("the flow table's node count passed its bound " + bound);
                }
                nodes = (int) next;
                b++;
            }
        }

        nodeCount = nodes;
        nodeAge = new double[nodes];
        nodeE = new double[nodes][d];
        nodeSlope = new double[nodes][d];
        nodeA = new double[nodes][d * d];
        nodeASlope = new double[derivatives == 2 ? nodes : 0][d * d];
        f = new double[derivatives + 1][nodes][d * d];
        g = new double[derivatives + 1][nodes][d * d];
        gaussAge = new double[nodes][];
        gaussE = new double[nodes][][];
        gaussA = new double[nodes][][];
        omega = new double[nodes][];
        eigen = new EigenDecomposition[nodes];
        m = new double[nodes][];
        mInverse = new double[nodes][];
    }

    private void build() {
        ComplexColtEigenSystem eigenSystem = new ComplexColtEigenSystem(d, false,
                ColtEigenSystem.defaultMaxConditionNumber, ColtEigenSystem.defaultMaxIterations);
        double[][] square = new double[d][d];
        double[][] first = new double[d][d];
        double[][] exponential = new double[d][d];
        double[] iexp = new double[d * d];
        double[] product = new double[d * d];
        double[] other = new double[d * d];
        double[] fallback = null;
        double[][] magnus = new double[MAGNUS_ROWS][d * d];
        double[] nodes = magnusNodes();
        int points = nodes.length;

        for (int b = 0; b < blockCount; b++) {
            int epoch = blockEpoch[b];
            double h = blockStep[b];
            int base = blockFirstNode[b];
            int cells = blockCells[b];

            for (int j = 0; j <= cells; j++) {
                int n = base + j;
                double age = j == cells ? blockEnd[b] : blockStart[b] + j * h;
                nodeAge[n] = age;
                getExtinctionHermite(age, nodeE[n]);
                buildGenerator(epoch, 1.0, nodeE[n], square);
                flatten(square, nodeA[n]);
                if (derivatives == 2) {
                    extinctionDerivative(nodeE[n], epoch, nodeSlope[n]);
                    buildGenerator(epoch, 0.0, nodeSlope[n], square);
                    flatten(square, nodeASlope[n]);
                }
            }

            setIdentity(f[0][base]);
            setIdentity(g[0][base]);
            for (int j = 0; j < cells; j++) {
                int n = base + j;
                double lower = nodeAge[n];
                gaussAge[n] = new double[points];
                gaussE[n] = new double[points][d];
                gaussA[n] = new double[points][d * d];
                for (int q = 0; q < points; q++) {
                    gaussAge[n][q] = lower + nodes[q] * h;
                    getExtinctionHermite(gaussAge[n][q], gaussE[n][q]);
                    buildGenerator(epoch, 1.0, gaussE[n][q], first);
                    flatten(first, gaussA[n][q]);
                }

                double[] w = new double[d * d];
                magnusExponent(h, gaussA[n], w, magnus);
                omega[n] = w;
                unflatten(w, square);

                EigenDecomposition decomposition = decompose(eigenSystem, square);
                m[n] = new double[d * d];
                mInverse[n] = new double[d * d];
                if (decomposition != null) {
                    eigen[n] = decomposition;
                    SpectralExpmAdjoint.exponential(1.0, decomposition, d, exponential, iexp);
                    flatten(exponential, m[n]);
                    SpectralExpmAdjoint.exponential(-1.0, decomposition, d, exponential, iexp);
                    flatten(exponential, mInverse[n]);
                } else {
                    if (fallback == null) fallback = new double[d * d];
                    flatten(square, fallback);
                    if (!finite(fallback)) throw new ArithmeticException("the exponent of a flow cell is not finite");
                    MatrixExponentialUtils.expmFlat(fallback, m[n], d);
                    for (int i = 0; i < d; i++) for (int k = 0; k < d; k++) square[i][k] = -square[i][k];
                    flatten(square, fallback);
                    MatrixExponentialUtils.expmFlat(fallback, mInverse[n], d);
                }
                multiply(m[n], f[0][n], f[0][n + 1], d);
                multiply(g[0][n], mInverse[n], g[0][n + 1], d);
            }

            for (int j = 0; j <= cells; j++) {
                int n = base + j;
                double[] a = nodeA[n];
                multiply(a, f[0][n], product, d);
                scaleInto(product, h, f[1][n]);
                multiply(g[0][n], a, other, d);
                scaleInto(other, -h, g[1][n]);
                if (derivatives == 2) {
                    double[] slope = nodeASlope[n];
                    double h2 = h * h;
                    double[] f2 = f[2][n];
                    multiply(a, product, f2, d);
                    multiplySlopeLeft(slope, f[0][n], product);
                    for (int k = 0; k < d * d; k++) f2[k] = h2 * (f2[k] + product[k]);
                    double[] g2 = g[2][n];
                    multiply(other, a, g2, d);
                    multiplySlopeRight(g[0][n], slope, product);
                    for (int k = 0; k < d * d; k++) g2[k] = h2 * (g2[k] - product[k]);
                }
            }
        }
    }

    static final long MAX_TABLE_BYTES = 1L << 29;

    static double bytesPerNode(int d) {
        return 176.0 * d * d + 16.0 * d + 760.0;
    }

    static boolean withinTableBudget(double bound, int d) {
        return bound * bytesPerNode(d) <= MAX_TABLE_BYTES;
    }

    static double nodeBound(double[] changes, double maxAge, double cellLength, double blockLength) {
        double bound = 0.0;
        for (int s = 0; s <= changes.length; s++) {
            double length = (s == changes.length ? maxAge : changes[s]) - (s == 0 ? 0.0 : changes[s - 1]);
            double blocks = Math.max(1.0, Math.ceil(length / blockLength));
            double cells = Math.max(1.0, Math.ceil(length / blocks / cellLength)) + 1.0;
            bound += blocks * (cells + 1.0);
        }
        return bound;
    }

    double nodeBound() {
        double sigma = getMaxTotalRate();
        if (!(sigma > 0.0) || Double.isInfinite(sigma)) return Double.NaN;
        return nodeBound(getBoundariesWithin(0.0, maxAge), maxAge, cellRateTime / sigma, blockRateTime / sigma);
    }

    private static String describeCount(double count) {
        return count <= Long.MAX_VALUE ? Long.toString((long) Math.ceil(count)) : Double.toString(count);
    }

    String budgetRefusal() {
        double sigma = getMaxTotalRate();
        if (!(sigma > 0.0) || Double.isInfinite(sigma)) return null;
        double bound = nodeBound();
        if (withinTableBudget(bound, d)) return null;
        return refusal(bound, sigma, maxAge, d);
    }

    private static String refusal(double bound, double sigma, double maxAge, int d) {
        return "the flow table would need up to " + describeCount(bound) + " nodes, about "
                + describeCount(bound * bytesPerNode(d) / (1 << 20)) + " MiB (sigma_max = " + sigma + ", maxAge = "
                + maxAge + ", " + d + " types), more than its " + (MAX_TABLE_BYTES >> 20) + " MiB budget allows";
    }

    static final double SOLVER_SYMMETRY_TOLERANCE = cern.colt.matrix.linalg.Property.DEFAULT.tolerance();

    static final double MIN_RELATIVE_EIGENVALUE_GAP = 1.0e-6;

    private EigenDecomposition decompose(ComplexColtEigenSystem eigenSystem, double[][] matrix) {
        if (nearlySymmetric(matrix)) return decomposeNearlySymmetric(eigenSystem, matrix);
        EigenDecomposition decomposition;
        try {
            decomposition = eigenSystem.decomposeMatrix(matrix);
        } catch (ArithmeticException e) {
            return null;
        }
        double[] v = decomposition.getEigenVectors();
        double[] vInverse = decomposition.getInverseEigenVectors();
        double condition = oneNorm(v, d) * oneNorm(vInverse, d);
        if (!(condition <= MAX_EIGENVECTOR_CONDITION)) {
            return null;
        }
        for (double x : decomposition.getEigenValues()) {
            if (Double.isNaN(x) || Double.isInfinite(x)) {
                return null;
            }
        }
        return decomposition;
    }

    static boolean nearlySymmetric(double[][] m) {
        boolean exact = true;
        for (int i = 0; i < m.length; i++) {
            for (int j = 0; j < i; j++) {
                double difference = Math.abs(m[i][j] - m[j][i]);
                if (!(difference <= SOLVER_SYMMETRY_TOLERANCE)) return false;
                if (difference != 0.0) exact = false;
            }
        }
        return !exact;
    }

    static EigenDecomposition decomposeNearlySymmetric(ComplexColtEigenSystem eigenSystem, double[][] matrix) {
        EigenDecomposition decomposition = decomposeSimilar(eigenSystem, matrix);
        if (decomposition == null) return null;
        int dim = matrix.length;
        double[] v = decomposition.getEigenVectors();
        double[] vInverse = decomposition.getInverseEigenVectors();
        double condition = oneNorm(v, dim) * oneNorm(vInverse, dim);
        if (!(condition <= MAX_EIGENVECTOR_CONDITION) || !finite(v) || !finite(vInverse)) {
            return null;
        }
        double[] values = decomposition.getEigenValues();
        if (!finite(values)) {
            return null;
        }
        boolean complex = values.length > dim;
        double radius = 0.0;
        double gap = Double.POSITIVE_INFINITY;
        for (int a = 0; a < dim; a++) {
            double imaginaryA = complex ? values[dim + a] : 0.0;
            radius = Math.max(radius, Math.hypot(values[a], imaginaryA));
            for (int b = a + 1; b < dim; b++) {
                double imaginaryB = complex ? values[dim + b] : 0.0;
                gap = Math.min(gap, Math.hypot(values[a] - values[b], imaginaryA - imaginaryB));
            }
        }
        if (!(gap > 0.0 && gap >= MIN_RELATIVE_EIGENVALUE_GAP * radius)) {
            return null;
        }
        return decomposition;
    }

    static EigenDecomposition decomposeSimilar(ComplexColtEigenSystem eigenSystem, double[][] matrix) {
        int dim = matrix.length;
        double[][] similar = new double[dim][dim];
        for (int i = 0; i < dim; i++) {
            for (int j = 0; j < dim; j++) similar[i][j] = matrix[i][j] * (similarityScale(i) / similarityScale(j));
        }
        for (int i = 0; i < dim; i++) {
            for (int j = 0; j < i; j++) {
                if (!(Math.abs(similar[i][j] - similar[j][i]) <= SOLVER_SYMMETRY_TOLERANCE)) {
                    return decomposeAndUnscale(eigenSystem, similar);
                }
            }
        }
        return null;
    }

    private static EigenDecomposition decomposeAndUnscale(ComplexColtEigenSystem eigenSystem, double[][] similar) {
        int dim = similar.length;
        EigenDecomposition decomposition;
        try {
            decomposition = eigenSystem.decomposeMatrix(similar);
        } catch (ArithmeticException e) {
            return null;
        }
        double[] vSimilar = decomposition.getEigenVectors();
        double[] vInverseSimilar = decomposition.getInverseEigenVectors();
        double[] v = new double[dim * dim];
        double[] vInverse = new double[dim * dim];
        for (int i = 0; i < dim; i++) {
            double scale = similarityScale(i);
            for (int k = 0; k < dim; k++) {
                v[i * dim + k] = vSimilar[i * dim + k] / scale;
                vInverse[k * dim + i] = vInverseSimilar[k * dim + i] * scale;
            }
        }
        return new EigenDecomposition(v, vInverse, decomposition.getEigenValues().clone());
    }

    private static double similarityScale(int i) {
        return (i & 1) == 0 ? 1.0 : 2.0;
    }

    private static boolean finite(double[] values) {
        for (double x : values) if (Double.isNaN(x) || Double.isInfinite(x)) return false;
        return true;
    }

    private void fallbackOmegaAdjoint(double[] omegaFlat, double[] mBar, double[] mInverseBar, double[][] out) {
        double[] point = new double[d * d];
        double[] result = new double[d * d];
        for (int pass = 0; pass < 2; pass++) {
            double s = pass == 0 ? 1.0 : -1.0;
            double[] bar = pass == 0 ? mBar : mInverseBar;
            for (int i = 0; i < d; i++) {
                for (int j = 0; j < d; j++) point[i * d + j] = s * omegaFlat[j * d + i];
            }
            if (!finite(point) || !finite(bar)) {
                throw new ArithmeticException("the adjoint of a flow cell's exponential is not finite");
            }
            MatrixExponentialUtils.frechetExpFlat(point, bar, result, d);
            for (int i = 0; i < d; i++) {
                for (int j = 0; j < d; j++) out[i][j] += s * result[i * d + j];
            }
        }
    }

    private static final double ROOT3 = Math.sqrt(3.0);
    private static final double ROOT15 = Math.sqrt(15.0);

    private static final double[] MAGNUS4_NODES = {0.5 - ROOT3 / 6.0, 0.5 + ROOT3 / 6.0};
    private static final double[] MAGNUS6_NODES = {0.5 - ROOT15 / 10.0, 0.5, 0.5 + ROOT15 / 10.0};

    private static final int ALPHA1 = 0, ALPHA2 = 1, ALPHA3 = 2, C1 = 3, P = 4, Q = 5, R = 6, TEMP1 = 7, TEMP2 = 8,
            ALPHA1_BAR = 9, ALPHA2_BAR = 10, ALPHA3_BAR = 11, C1_BAR = 12, P_BAR = 13, Q_BAR = 14, R_BAR = 15,
            YX = 16, U = 17, MAGNUS_ROWS = 18;

    private double[] magnusNodes() {
        return magnusOrder == 4 ? MAGNUS4_NODES : MAGNUS6_NODES;
    }

    private void magnusExponent(double h, double[][] a, double[] out, double[][] scratch) {
        final int size = d * d;
        double[] alpha1 = scratch[ALPHA1];
        double[] alpha3 = scratch[ALPHA3];
        double[] p = scratch[P];
        double[] q = scratch[Q];
        double[] t1 = scratch[TEMP1];
        if (magnusOrder == 4) {
            double half = 0.5 * h;
            double kappa = ROOT3 * h * h / 12.0;
            commutator(a[1], a[0], t1, scratch);
            for (int k = 0; k < size; k++) out[k] = half * (a[0][k] + a[1][k]) + kappa * t1[k];
            return;
        }
        magnusPrepareSixth(h, a, scratch);
        for (int k = 0; k < size; k++) {
            out[k] = alpha1[k] + alpha3[k] / 12.0;
        }
        commutator(p, q, t1, scratch);
        for (int k = 0; k < size; k++) out[k] += t1[k] / 240.0;
    }

    private void magnusAdjoint(double h, double[][] a, double[] omegaBar, double[][] aBar, double[][] scratch) {
        final int size = d * d;
        double[] alpha1 = scratch[ALPHA1];
        double[] alpha2 = scratch[ALPHA2];
        double[] p = scratch[P];
        double[] q = scratch[Q];
        double[] r = scratch[R];
        double[] t1 = scratch[TEMP1];
        double[] t2 = scratch[TEMP2];
        double[] alpha1Bar = scratch[ALPHA1_BAR];
        double[] alpha2Bar = scratch[ALPHA2_BAR];
        double[] alpha3Bar = scratch[ALPHA3_BAR];
        double[] c1Bar = scratch[C1_BAR];
        double[] pBar = scratch[P_BAR];
        double[] qBar = scratch[Q_BAR];
        double[] rBar = scratch[R_BAR];
        if (magnusOrder == 4) {
            Arrays.fill(aBar[0], 0.0);
            Arrays.fill(aBar[1], 0.0);
            double half = 0.5 * h;
            double kappa = ROOT3 * h * h / 12.0;
            commutatorAdjoint(a[1], a[0], omegaBar, aBar[1], aBar[0], kappa, half, scratch);
            return;
        }
        magnusPrepareSixth(h, a, scratch);
        Arrays.fill(alpha1Bar, 0.0);
        Arrays.fill(alpha2Bar, 0.0);
        Arrays.fill(alpha3Bar, 0.0);
        Arrays.fill(c1Bar, 0.0);
        Arrays.fill(pBar, 0.0);
        Arrays.fill(qBar, 0.0);
        Arrays.fill(rBar, 0.0);

        commutatorAdjoint(p, q, omegaBar, pBar, qBar, 1.0 / 240.0, 0.0, scratch);
        for (int k = 0; k < size; k++) {
            alpha1Bar[k] = omegaBar[k] - 20.0 * pBar[k];
            alpha3Bar[k] = omegaBar[k] / 12.0 - pBar[k];
            c1Bar[k] = pBar[k];
            alpha2Bar[k] = qBar[k];
        }
        Arrays.fill(t2, 0.0);
        commutatorAdjoint(alpha1, r, qBar, t2, rBar, -1.0 / 60.0, 0.0, scratch);
        for (int k = 0; k < size; k++) {
            alpha1Bar[k] += t2[k];
            alpha3Bar[k] += 2.0 * rBar[k];
            c1Bar[k] += rBar[k];
        }
        Arrays.fill(t2, 0.0);
        Arrays.fill(t1, 0.0);
        commutatorAdjoint(alpha1, alpha2, c1Bar, t2, t1, 1.0, 0.0, scratch);
        for (int k = 0; k < size; k++) {
            alpha1Bar[k] += t2[k];
            alpha2Bar[k] += t1[k];
        }

        double s2 = ROOT15 * h / 3.0;
        double s3 = 10.0 * h / 3.0;
        for (int k = 0; k < size; k++) {
            aBar[0][k] = -s2 * alpha2Bar[k] + s3 * alpha3Bar[k];
            aBar[1][k] = h * alpha1Bar[k] - 2.0 * s3 * alpha3Bar[k];
            aBar[2][k] = s2 * alpha2Bar[k] + s3 * alpha3Bar[k];
        }
    }

    private void magnusPrepareSixth(double h, double[][] a, double[][] scratch) {
        final int size = d * d;
        double[] alpha1 = scratch[ALPHA1];
        double[] alpha2 = scratch[ALPHA2];
        double[] alpha3 = scratch[ALPHA3];
        double[] c1 = scratch[C1];
        double[] p = scratch[P];
        double[] q = scratch[Q];
        double[] r = scratch[R];
        double[] t2 = scratch[TEMP2];
        double s2 = ROOT15 * h / 3.0;
        double s3 = 10.0 * h / 3.0;
        for (int k = 0; k < size; k++) {
            alpha1[k] = h * a[1][k];
            alpha2[k] = s2 * (a[2][k] - a[0][k]);
            alpha3[k] = s3 * (a[2][k] - 2.0 * a[1][k] + a[0][k]);
        }
        commutator(alpha1, alpha2, c1, scratch);
        for (int k = 0; k < size; k++) r[k] = 2.0 * alpha3[k] + c1[k];
        commutator(alpha1, r, t2, scratch);
        for (int k = 0; k < size; k++) {
            q[k] = alpha2[k] - t2[k] / 60.0;
            p[k] = -20.0 * alpha1[k] - alpha3[k] + c1[k];
        }
    }

    private void commutator(double[] x, double[] y, double[] out, double[][] scratch) {
        final int size = d * d;
        double[] yx = scratch[YX];
        multiply(x, y, out, d);
        multiply(y, x, yx, d);
        for (int k = 0; k < size; k++) out[k] -= yx[k];
    }

    private void commutatorAdjoint(double[] x, double[] y, double[] bar, double[] xBar, double[] yBar,
                                   double weight, double linear, double[][] scratch) {
        final int size = d * d;
        double[] u = scratch[U];
        multiplyTransposedLeft(bar, y, u, d);
        for (int k = 0; k < size; k++) xBar[k] += linear * bar[k] + weight * u[k];
        multiplyTransposedFirst(y, bar, u, d);
        for (int k = 0; k < size; k++) xBar[k] -= weight * u[k];
        multiplyTransposedFirst(x, bar, u, d);
        for (int k = 0; k < size; k++) yBar[k] += linear * bar[k] + weight * u[k];
        multiplyTransposedLeft(bar, x, u, d);
        for (int k = 0; k < size; k++) yBar[k] -= weight * u[k];
    }

    private static final int LOWER_WEIGHTS = 0, UPPER_WEIGHTS = 1, ROWS = 2, CROSSINGS = 3;

    double[][][] newBranchScratch() {
        return new double[][][]{new double[2][derivatives + 1], new double[2][derivatives + 1], new double[2][d],
                new double[4][d]};
    }

    boolean isWithinStepBudget(double span) {
        return span <= maxAge;
    }

    void applyPropagator(double lower, double upper, double[] in, double[] out, double[][][] scratch) {
        if (!hasPropagators()) throw new ArithmeticException("flow table could not be built");
        if (!(upper > lower)) {
            System.arraycopy(in, 0, out, 0, d);
            return;
        }
        double[][] upperWeights = scratch[UPPER_WEIGHTS];
        double[] x = scratch[ROWS][0];
        int lowerBlock = blockForLower(lower);
        int upperBlock = blockForUpper(upper);
        liftThroughBlocks(lowerBlock, upperBlock, lower, in, scratch);
        int cell = locateInBlock(upperBlock, upper, upperWeights);
        read(f, cell, upperWeights, x, out);
    }

    private int liftThroughBlocks(int lowerBlock, int upperBlock, double lower, double[] in, double[][][] scratch) {
        double[][] lowerWeights = scratch[LOWER_WEIGHTS];
        double[] x = scratch[ROWS][0];
        double[] y = scratch[ROWS][1];
        int crossings = upperBlock - lowerBlock;
        if (scratch[CROSSINGS].length < crossings + 1) scratch[CROSSINGS] = new double[crossings + 1][d];
        double[][] crossingInputs = scratch[CROSSINGS];
        int lowerCell = locateInBlock(lowerBlock, lower, lowerWeights);
        read(g, lowerCell, lowerWeights, in, x);
        for (int c = 0; c < crossings; c++) {
            System.arraycopy(x, 0, crossingInputs[c], 0, d);
            multiplyVector(f[0][lastNode(lowerBlock + c)], x, y);
            System.arraycopy(y, 0, x, 0, d);
        }
        return lowerCell;
    }

    void applyAdjoint(double lower, double upper, double[] stateAtLower, double[] adjointAtUpper, double[] adjointOut,
                      double[][][] accumulators, double[][][] scratch) {
        if (!(upper > lower)) {
            System.arraycopy(adjointAtUpper, 0, adjointOut, 0, d);
            return;
        }
        int lowerBlock = blockForLower(lower);
        int upperBlock = blockForUpper(upper);
        int lowerCell = liftThroughBlocks(lowerBlock, upperBlock, lower, stateAtLower, scratch);
        unwind(lowerBlock, upperBlock, lowerCell, upper, stateAtLower, adjointAtUpper, adjointOut, accumulators,
                scratch);
    }

    private void unwind(int lowerBlock, int upperBlock, int lowerCell, double upper, double[] stateAtLower,
                        double[] adjointAtUpper, double[] adjointOut, double[][][] accumulators,
                        double[][][] scratch) {
        double[][] lowerWeights = scratch[LOWER_WEIGHTS];
        double[][] upperWeights = scratch[UPPER_WEIGHTS];
        double[] x = scratch[ROWS][0];
        double[] y = scratch[ROWS][1];
        double[][] crossingInputs = scratch[CROSSINGS];
        int crossings = upperBlock - lowerBlock;
        int upperCell = locateInBlock(upperBlock, upper, upperWeights);
        readTransposedAndDeposit(f, accumulators, 0, upperCell, upperWeights, adjointAtUpper, x, y);
        for (int c = crossings - 1; c >= 0; c--) {
            int last = lastNode(lowerBlock + c);
            addOuter(accumulators[0][last], 1.0, y, crossingInputs[c]);
            multiplyTransposedVector(f[0][last], y, x);
            System.arraycopy(x, 0, y, 0, d);
        }
        readTransposedAndDeposit(g, accumulators, derivatives + 1, lowerCell, lowerWeights, y, stateAtLower,
                adjointOut);
    }

    double[][][] newAdjointAccumulators() {
        return new double[2 * (derivatives + 1)][nodeCount][d * d];
    }

    static void clearAccumulators(double[][][] accumulators) {
        for (double[][] rows : accumulators) {
            for (double[] row : rows) Arrays.fill(row, 0.0);
        }
    }

    void sweepAdjoint(double[][][] accumulators, MultiTypeBirthDeathLikelihood sums) {
        final int dd = d * d;
        double[] t1 = new double[dd];
        double[] t2 = new double[dd];
        double[] t3 = new double[dd];
        double[] t4 = new double[dd];
        double[] aBar = new double[dd];
        double[] aSlopeBar = new double[dd];
        double[] mBar = new double[dd];
        double[] mInverseBar = new double[dd];
        double[][] square = new double[d][d];
        double[][] squareBar = new double[d][d];
        double[][] omegaBar = new double[d][d];
        double[] eigenGradient = new double[dd];
        SpectralExpmAdjoint.Workspace spectral = new SpectralExpmAdjoint.Workspace(d);
        double[] temp = new double[dd];
        double[] product = new double[dd];
        double[] omegaBarFlat = new double[dd];
        double[][] magnus = new double[MAGNUS_ROWS][dd];
        double[][] gaussBar = new double[magnusNodes().length][dd];
        double[][] forwardBar = accumulators[0];
        double[][] inverseBar = accumulators[derivatives + 1];

        for (int b = 0; b < blockCount; b++) {
            int epoch = blockEpoch[b];
            double h = blockStep[b];
            int base = blockFirstNode[b];
            for (int j = blockCells[b]; j >= 0; j--) {
                int n = base + j;
                Arrays.fill(aBar, 0.0);
                nodeAdjoint(n, h, aBar, aSlopeBar, t1, t2, t3, t4, accumulators);
                unflatten(aBar, square);
                sums.accumulateDense(epoch, nodeAge[n], square, nodeE[n]);
                if (derivatives == 2) {
                    unflatten(aSlopeBar, square);
                    sums.accumulateSlope(epoch, nodeAge[n], square, nodeSlope[n], nodeE[n]);
                }
                if (j == 0) break;

                int c = n - 1;
                double[] fNext = forwardBar[n];
                double[] gNext = inverseBar[n];
                multiplyTransposedLeft(fNext, f[0][c], mBar);
                multiplyTransposedFirst(g[0][c], gNext, mInverseBar);
                multiplyTransposedFirst(m[c], fNext, t1);
                for (int k = 0; k < dd; k++) forwardBar[c][k] += t1[k];
                multiplyTransposedLeft(gNext, mInverse[c], t1);
                for (int k = 0; k < dd; k++) inverseBar[c][k] += t1[k];

                for (double[] row : omegaBar) Arrays.fill(row, 0.0);
                if (eigen[c] != null) {
                    Arrays.fill(eigenGradient, 0.0);
                    unflatten(mBar, squareBar);
                    SpectralExpmAdjoint.addExponentialAdjoint(1.0, eigen[c], d, squareBar, eigenGradient, spectral);
                    unflatten(mInverseBar, squareBar);
                    SpectralExpmAdjoint.addExponentialAdjoint(-1.0, eigen[c], d, squareBar, eigenGradient, spectral);
                    SpectralExpmAdjoint.fromEigenBasis(eigen[c], d, eigenGradient, omegaBar, temp, product);
                } else {
                    fallbackOmegaAdjoint(omega[c], mBar, mInverseBar, omegaBar);
                }
                flatten(omegaBar, omegaBarFlat);
                magnusAdjoint(h, gaussA[c], omegaBarFlat, gaussBar, magnus);
                for (int q = 0; q < gaussBar.length; q++) {
                    unflatten(gaussBar[q], square);
                    sums.accumulateDense(epoch, gaussAge[c][q], square, gaussE[c][q]);
                }
            }
        }
    }

    private void nodeAdjoint(int n, double h, double[] aBar, double[] aSlopeBar, double[] t1, double[] t2, double[] t3,
                             double[] t4, double[][][] accumulators) {
        final int dd = d * d;
        int inverse = derivatives + 1;
        double[] a = nodeA[n];
        double[] fn = f[0][n];
        double[] gn = g[0][n];
        double[] fValueBar = accumulators[0][n];
        double[] gValueBar = accumulators[inverse][n];
        double[] f1Bar = accumulators[1][n];
        double[] g1Bar = accumulators[inverse + 1][n];

        if (derivatives < 2) {
            multiplyTransposedFirst(a, f1Bar, t1);
            for (int k = 0; k < dd; k++) fValueBar[k] += h * t1[k];
            multiplyTransposedLeft(f1Bar, fn, t1);
            for (int k = 0; k < dd; k++) aBar[k] += h * t1[k];
            multiplyTransposedLeft(g1Bar, a, t1);
            for (int k = 0; k < dd; k++) gValueBar[k] -= h * t1[k];
            multiplyTransposedFirst(gn, g1Bar, t1);
            for (int k = 0; k < dd; k++) aBar[k] -= h * t1[k];
            return;
        }

        double h2 = h * h;
        double[] slope = nodeASlope[n];
        double[] f1 = f[1][n];
        double[] g1 = g[1][n];
        double[] f2Bar = accumulators[2][n];
        double[] g2Bar = accumulators[inverse + 2][n];

        multiplyTransposedFirst(a, f2Bar, t1);
        for (int k = 0; k < dd; k++) t1[k] = h * f1Bar[k] + h2 * t1[k];
        multiplyTransposedFirst(a, t1, t2);
        slopeTransposedTimes(slope, f2Bar, t3);
        for (int k = 0; k < dd; k++) fValueBar[k] += t2[k] + h2 * t3[k];
        multiplyTransposedLeft(t1, fn, t2);
        multiplyTransposedLeft(f2Bar, f1, t3);
        for (int k = 0; k < dd; k++) aBar[k] += t2[k] + h * t3[k];
        slopeOuter(f2Bar, fn, h2, aSlopeBar, false, t4);

        multiplyTransposedLeft(g2Bar, a, t1);
        for (int k = 0; k < dd; k++) t1[k] = h2 * t1[k] - h * g1Bar[k];
        multiplyTransposedLeft(t1, a, t2);
        timesSlopeTransposed(g2Bar, slope, t3);
        for (int k = 0; k < dd; k++) gValueBar[k] += t2[k] - h2 * t3[k];
        multiplyTransposedFirst(gn, t1, t2);
        multiplyTransposedFirst(g1, g2Bar, t3);
        for (int k = 0; k < dd; k++) aBar[k] += t2[k] - h * t3[k];
        slopeOuter(gn, g2Bar, -h2, aSlopeBar, true, t4);
    }

    private void slopeTransposedTimes(double[] slope, double[] x, double[] out) {
        if (!slopeDiagonal) {
            multiplyTransposedFirst(slope, x, out);
            return;
        }
        for (int i = 0; i < d; i++) {
            double s = slope[i * d + i];
            int row = i * d;
            for (int j = 0; j < d; j++) out[row + j] = s * x[row + j];
        }
    }

    private void timesSlopeTransposed(double[] x, double[] slope, double[] out) {
        if (!slopeDiagonal) {
            multiplyTransposedLeft(x, slope, out);
            return;
        }
        for (int i = 0; i < d; i++) {
            int row = i * d;
            for (int j = 0; j < d; j++) out[row + j] = x[row + j] * slope[j * d + j];
        }
    }

    private void slopeOuter(double[] left, double[] right, double weight, double[] out, boolean accumulate,
                            double[] scratch) {
        if (!slopeDiagonal) {
            if (!accumulate) Arrays.fill(out, 0, d * d, 0.0);
            if (accumulate) {
                multiplyTransposedFirst(left, right, scratch);
            } else {
                multiplyTransposedLeft(left, right, scratch);
            }
            for (int k = 0; k < d * d; k++) out[k] += weight * scratch[k];
            return;
        }
        if (!accumulate) Arrays.fill(out, 0, d * d, 0.0);
        for (int a = 0; a < d; a++) {
            double sum = 0.0;
            if (accumulate) {
                for (int i = 0; i < d; i++) sum += left[i * d + a] * right[i * d + a];
            } else {
                int row = a * d;
                for (int j = 0; j < d; j++) sum += left[row + j] * right[row + j];
            }
            out[a * d + a] += weight * sum;
        }
    }

    private void ensureClusterTable() {
        if (clusterFilled >= 0) return;
        int k = clusterThreshold;
        if (k < 2) {
            throw new IllegalArgumentException("the cluster form needs a size threshold of at least 2, got " + k);
        }
        int insideWidth = clusterWidth;
        double[][] nodes = new double[gridSize + 1][];
        clusterSlopes = new double[getSlopeRowCount()][];
        clusterStages = new double[gridSize][];

        clusterALow = new double[d][d];
        clusterAMid = new double[d][d];
        clusterAHigh = new double[d][d];
        clusterASlope = new double[d][d];
        clusterEMid = new double[d];
        clusterYIn = new double[insideWidth];
        clusterK1 = new double[insideWidth];
        clusterK2 = new double[insideWidth];
        clusterK3 = new double[insideWidth];
        clusterK4 = new double[insideWidth];
        clusterStage = new double[insideWidth];
        clusterTails = new double[k * d];
        clusterBirthOperated = new double[d];
        clusterSum = new double[d];

        nodes[0] = new double[insideWidth];
        clusterNodes = nodes;
        insideSlopes(0);
        clusterFilled = 0;
    }

    double[] readCluster(double age) {
        double[] at = new double[READ_SIZE];
        locate(age, at);
        int node = (int) at[READ_NODE];
        int need = at[READ_INTERIOR] != 0.0 ? node + 1 : node;
        if (clusterFilled < need) fillInside(need);
        double[] values = new double[clusterWidth];
        readHermite(at, clusterNodes, clusterSlopes, 0, clusterWidth, values);
        return values;
    }

    double[] clusterNormaliser(double age, double[] values) {
        int epoch = getEpochIndex(age);
        double[] out = new double[d];
        synchronized (clusterLock) {
            ensureClusterTable();
            ck(epoch, values, out);
        }
        return out;
    }

    private void fillInside(int upTo) {
        synchronized (clusterLock) {
            ensureClusterTable();
            for (int n = clusterFilled; n < upTo; n++) {
                stepInside(n);
                insideSlopes(n + 1);
                clusterFilled = n + 1;
            }
        }
    }

    private double[] row(int n) {
        if (clusterNodes[n] == null) clusterNodes[n] = new double[clusterWidth];
        return clusterNodes[n];
    }

    private double[] slopeRow(int r) {
        if (clusterSlopes[r] == null) clusterSlopes[r] = new double[clusterWidth];
        return clusterSlopes[r];
    }

    private void stepInside(int n) {
        int epoch = getCellEpoch(n);
        double h = getCellStep(n);
        final int w = clusterWidth;
        double[] yIn = clusterYIn, k1 = clusterK1, k2 = clusterK2, k3 = clusterK3, k4 = clusterK4;
        double[] stage = clusterStage, eMid = clusterEMid;
        double[][] aLow = clusterALow, aMid = clusterAMid, aHigh = clusterAHigh;
        double[] kept = new double[2 * w + d];
        readCell(n, 0.5, eMid);
        System.arraycopy(eMid, 0, kept, 2 * w, d);
        System.arraycopy(clusterNodes[n], 0, yIn, 0, w);
        if (clusterLowNode != n || clusterLowEpoch != epoch) {
            buildGenerator(epoch, 1.0, getExtinctionAtNode(n), aLow);
            insideRhs(epoch, aLow, yIn, k1);
        }
        buildGenerator(epoch, 1.0, eMid, aMid);
        buildGenerator(epoch, 1.0, getExtinctionAtNode(n + 1), aHigh);
        clusterHighNode = n + 1;
        clusterHighEpoch = epoch;
        for (int c = 0; c < w; c++) stage[c] = yIn[c] + 0.5 * h * k1[c];
        insideRhs(epoch, aMid, stage, k2);
        for (int c = 0; c < w; c++) stage[c] = yIn[c] + 0.5 * h * k2[c];
        System.arraycopy(stage, 0, kept, 0, w);
        insideRhs(epoch, aMid, stage, k3);
        for (int c = 0; c < w; c++) stage[c] = yIn[c] + h * k3[c];
        System.arraycopy(stage, 0, kept, w, w);
        insideRhs(epoch, aHigh, stage, k4);
        double[] next = row(n + 1);
        for (int c = 0; c < w; c++) {
            next[c] = yIn[c] + h / 6.0 * (k1[c] + 2.0 * k2[c] + 2.0 * k3[c] + k4[c]);
        }
        clusterStages[n] = kept;
        clusterLowNode = -1;
    }

    private void insideSlopes(int m) {
        double[] e = getExtinctionAtNode(m);
        System.arraycopy(clusterNodes[m], 0, clusterYIn, 0, clusterWidth);
        if (isPieceBoundary(m)) insideSlope(m, gridSize + pieceOfNode(m), e);
        insideSlope(m, m, e);
        clusterLowNode = m;
        clusterLowEpoch = getSlopeEpoch(m);
    }

    private void insideSlope(int m, int r, double[] e) {
        int epoch = getSlopeEpoch(r);
        double[][] a = clusterASlope;
        if (clusterHighNode == m && clusterHighEpoch == epoch) {
            a = clusterAHigh;
        } else {
            buildGenerator(epoch, 1.0, e, clusterASlope);
        }
        insideRhs(epoch, a, clusterYIn, clusterK1);
        System.arraycopy(clusterK1, 0, slopeRow(r), 0, clusterWidth);
    }

    private void insideRhs(int epoch, double[][] a, double[] y, double[] out) {
        final int k = clusterThreshold;
        double[] sum = clusterSum, birthOperated = clusterBirthOperated;
        for (int n = 1; n < k; n++) {
            int at = (n - 1) * d;
            if (n == 1) {
                for (int i = 0; i < d; i++) sum[i] = getSamplingRate(epoch, i);
            } else {
                Arrays.fill(sum, 0.0);
                for (int x = 1; x <= n - 1; x++) {
                    birth(epoch, y, (n - x - 1) * d, birthOperated);
                    int gx = (x - 1) * d;
                    for (int i = 0; i < d; i++) sum[i] += y[gx + i] * birthOperated[i];
                }
            }
            for (int i = 0; i < d; i++) {
                double[] ai = a[i];
                double v = 0.0;
                for (int j = 0; j < d; j++) v += ai[j] * y[at + j];
                out[at + i] = v + sum[i];
            }
        }
        int hAt = (k - 1) * d;
        ck(epoch, y, sum);
        for (int i = 0; i < d; i++) {
            double[] ai = a[i];
            double v = 0.0;
            for (int j = 0; j < d; j++) v += ai[j] * y[hAt + j];
            out[hAt + i] = v + sum[i];
        }
    }

    private void ck(int epoch, double[] y, double[] out) {
        final int k = clusterThreshold;
        double[] tails = clusterTails, birthOperated = clusterBirthOperated;
        int hAt = (k - 1) * d;
        System.arraycopy(y, hAt, tails, (k - 1) * d, d);
        for (int m = k - 1; m >= 1; m--) {
            int to = (m - 1) * d, from = m * d, g = (m - 1) * d;
            for (int i = 0; i < d; i++) tails[to + i] = tails[from + i] + y[g + i];
        }
        birth(epoch, tails, 0, birthOperated);
        int last = (k - 2) * d;
        for (int i = 0; i < d; i++) out[i] = tails[last + i] * birthOperated[i];
        for (int a = 1; a <= k - 2; a++) {
            birth(epoch, tails, (k - a - 1) * d, birthOperated);
            int g = (a - 1) * d;
            for (int i = 0; i < d; i++) out[i] += y[g + i] * birthOperated[i];
        }
    }

    private void birth(int epoch, double[] y, int offset, double[] out) {
        boolean clado = isCladogenetic();
        double[] lambda = getBirthRates(epoch);
        double[][] cross = getCrossBirthMatrix(epoch);
        for (int i = 0; i < d; i++) {
            double v = lambda[i] * y[offset + i];
            if (clado) {
                double[] row = cross[i];
                for (int j = 0; j < d; j++) {
                    if (j != i) v += row[j] * y[offset + j];
                }
            }
            out[i] = v;
        }
    }

    void fillCluster(int n) {
        if (clusterFilled < n) fillInside(n);
    }

    double[] clusterRow(int n) { return clusterNodes[n].clone(); }

    private static final int CLUSTER_ROWS = 0, CLUSTER_A_LOW = 1, CLUSTER_A_MID = 2, CLUSTER_A_HIGH = 3,
            CLUSTER_A_SLOPE = 4, CLUSTER_DENSE = 5;
    private static final int CLUSTER_E_MID = 0, CLUSTER_E_BAR = 1, CLUSTER_E_BAR_MID = 2, CLUSTER_LV = 3,
            CLUSTER_WEIGHTED = 4, CLUSTER_TAILS = 5, CLUSTER_TAILS_BAR = 6, CLUSTER_CBAR = 7, CLUSTER_CUM = 8;

    double[][][] newClusterAdjoint() {
        return new double[][][]{new double[gridSize + 1][], new double[getSlopeRowCount()][]};
    }

    private double[][][] newClusterScratch() {
        int k = clusterThreshold;
        double[][] rows = {new double[d], new double[d], new double[d], new double[d], new double[d],
                new double[k * d], new double[k * d], new double[d], new double[d]};
        return new double[][][]{rows, new double[d][d], new double[d][d], new double[d][d], new double[d][d],
                new double[d][d]};
    }

    private static double[] pointRow(double[][][] adjoint, int n, int width) {
        double[][] point = adjoint[0];
        if (point[n] == null) point[n] = new double[width];
        return point[n];
    }

    private static double[] slopeSourceRow(double[][][] adjoint, int r, int width) {
        double[][] slope = adjoint[1];
        if (slope[r] == null) slope[r] = new double[width];
        return slope[r];
    }

    private static int topInside(double[][][] adjoint) {
        double[][] point = adjoint[0];
        for (int n = point.length - 1; n >= 0; n--) {
            if (point[n] != null) return n;
        }
        return -1;
    }

    private void deposit(double[][][] adjoint, double[] at, int offset, int count, double[] cot) {
        int node = (int) at[READ_NODE];
        boolean interior = at[READ_INTERIOR] != 0.0;
        pointRow(adjoint, node, clusterWidth);
        if (interior) {
            pointRow(adjoint, node + 1, clusterWidth);
            slopeSourceRow(adjoint, (int) at[READ_SLOPE_LOW], clusterWidth);
            slopeSourceRow(adjoint, (int) at[READ_SLOPE_HIGH], clusterWidth);
        }
        addTransposedRead(at, cot, count, adjoint[0], adjoint[1], offset);
    }

    void depositClusterNormaliser(double[][][] adjoint, double age, double[] values, double[] cbar,
                                  MultiTypeBirthDeathLikelihood core) {
        double[] cot = new double[clusterWidth];
        synchronized (clusterLock) {
            ckTranspose(getEpochIndex(age), values, cbar, cot, core, newClusterScratch());
        }
        double[] at = new double[READ_SIZE];
        locate(age, at);
        deposit(adjoint, at, 0, clusterWidth, cot);
    }

    void sweepCluster(double[][][] adjoint, MultiTypeBirthDeathLikelihood core) {
        synchronized (clusterLock) {
            double[][][] scratch = newClusterScratch();
            flushSlopes(adjoint, core, scratch);
            sweepInside(adjoint, core, scratch);
        }
    }

    private void flushSlopes(double[][][] adjoint, MultiTypeBirthDeathLikelihood core, double[][][] scratch) {
        final int insideWidth = clusterWidth;
        double[][] slope = adjoint[1];
        double[][] aSlopeT = scratch[CLUSTER_A_SLOPE];
        double[] eBar = scratch[CLUSTER_ROWS][CLUSTER_E_BAR], yIn = clusterYIn;
        double[] k = new double[insideWidth], yBar = new double[insideWidth];
        for (int r = 0; r < slope.length; r++) {
            double[] row = slope[r];
            if (row == null) continue;
            int nd = getSlopeNode(r);
            int epoch = getSlopeEpoch(r);
            boolean anyInside = false;
            for (int c = 0; c < insideWidth; c++) {
                k[c] = row[c];
                if (k[c] != 0.0) anyInside = true;
            }
            if (anyInside) {
                double[] e = getExtinctionAtNode(nd);
                buildGenerator(epoch, 1.0, e, aSlopeT);
                System.arraycopy(clusterNodes[nd], 0, yIn, 0, insideWidth);
                Arrays.fill(yBar, 0.0);
                insideTranspose(epoch, aSlopeT, e, yIn, k, yBar, eBar, core, scratch);
                double[] target = pointRow(adjoint, nd, insideWidth);
                for (int c = 0; c < insideWidth; c++) target[c] += yBar[c];
                core.addExtinctionAtNode(nd, eBar);
            }
        }
    }

    private void sweepInside(double[][][] adjoint, MultiTypeBirthDeathLikelihood core, double[][][] scratch) {
        int topInside = topInside(adjoint);
        if (topInside <= 0) return;
        double[][] point = adjoint[0];
        double[] eMidT = scratch[CLUSTER_ROWS][CLUSTER_E_MID], eBarMid = scratch[CLUSTER_ROWS][CLUSTER_E_BAR_MID];
        double[][] aMidT = scratch[CLUSTER_A_MID];
        final int w = clusterWidth;
        double[] yb = new double[w], y0b = new double[w], kb = new double[w], sb = new double[w];
        double[] y0 = new double[w], s2 = new double[w], s3 = new double[w], s4 = new double[w];
        double[] eb1 = new double[d], eb0 = new double[d], ebm = new double[d];
        double[][] low = scratch[CLUSTER_A_LOW], high = scratch[CLUSTER_A_HIGH];
        int lowEpoch = -1;
        if (point[topInside] != null) System.arraycopy(point[topInside], 0, yb, 0, w);
        for (int n = topInside - 1; n >= 0; n--) {
            int epoch = getCellEpoch(n);
            double h = getCellStep(n);
            double[] e0 = getExtinctionAtNode(n), e1 = getExtinctionAtNode(n + 1);
            double[] kept = clusterStages[n];
            System.arraycopy(kept, 2 * w, eMidT, 0, d);
            if (lowEpoch == epoch) {
                double[][] swap = high;
                high = low;
                low = swap;
            } else {
                buildGenerator(epoch, 1.0, e1, high);
            }
            buildGenerator(epoch, 1.0, eMidT, aMidT);
            buildGenerator(epoch, 1.0, e0, low);
            lowEpoch = epoch;
            System.arraycopy(clusterNodes[n], 0, y0, 0, w);
            double[] slope0 = clusterSlopes[n];
            for (int c = 0; c < w; c++) s2[c] = y0[c] + 0.5 * h * slope0[c];
            System.arraycopy(kept, 0, s3, 0, w);
            System.arraycopy(kept, w, s4, 0, w);
            for (int c = 0; c < w; c++) kb[c] = h / 6.0 * yb[c];
            Arrays.fill(sb, 0.0);
            insideTranspose(epoch, high, e1, s4, kb, sb, eb1, core, scratch);
            for (int c = 0; c < w; c++) {
                y0b[c] = yb[c] + sb[c];
                kb[c] = h / 3.0 * yb[c] + h * sb[c];
            }
            Arrays.fill(sb, 0.0);
            insideTranspose(epoch, aMidT, eMidT, s3, kb, sb, ebm, core, scratch);
            for (int c = 0; c < w; c++) {
                y0b[c] += sb[c];
                kb[c] = h / 3.0 * yb[c] + 0.5 * h * sb[c];
            }
            for (int c = 0; c < d; c++) eBarMid[c] = ebm[c];
            Arrays.fill(sb, 0.0);
            insideTranspose(epoch, aMidT, eMidT, s2, kb, sb, ebm, core, scratch);
            for (int c = 0; c < w; c++) {
                y0b[c] += sb[c];
                kb[c] = h / 6.0 * yb[c] + 0.5 * h * sb[c];
            }
            for (int c = 0; c < d; c++) eBarMid[c] += ebm[c];
            Arrays.fill(sb, 0.0);
            insideTranspose(epoch, low, e0, y0, kb, sb, eb0, core, scratch);
            for (int c = 0; c < w; c++) y0b[c] += sb[c];
            core.addExtinctionAtNode(n + 1, eb1);
            core.addExtinctionAtNode(n, eb0);
            core.addExtinctionInCell(n, 0.5, eBarMid);
            double[] own = point[n];
            for (int c = 0; c < w; c++) yb[c] = y0b[c] + (own == null ? 0.0 : own[c]);
        }
    }

    private void insideTranspose(int epoch, double[][] a, double[] e, double[] y, double[] kbar, double[] yBar,
                                 double[] eOut, MultiTypeBirthDeathLikelihood core, double[][][] scratch) {
        final int k = clusterThreshold;
        double[][] dense = scratch[CLUSTER_DENSE];
        double[] cbarT = scratch[CLUSTER_ROWS][CLUSTER_CBAR];
        for (double[] row : dense) Arrays.fill(row, 0.0);
        for (int block = 0; block < k; block++) {
            int at = block * d;
            for (int i = 0; i < d; i++) {
                double ki = kbar[at + i];
                if (ki == 0.0) continue;
                double[] ai = a[i];
                double[] xi = dense[i];
                for (int j = 0; j < d; j++) {
                    yBar[at + j] += ai[j] * ki;
                    xi[j] += ki * y[at + j];
                }
            }
        }
        core.scatterDense(epoch, e, dense, eOut);
        for (int i = 0; i < d; i++) if (kbar[i] != 0.0) core.addRate(core.samplingIndex(epoch, i), kbar[i]);
        for (int n = 2; n <= k - 1; n++) {
            int at = (n - 1) * d;
            for (int x = 1; x <= n - 1; x++) {
                int b = n - x;
                birthProductTranspose(epoch, kbar, at, y, (x - 1) * d, y, (b - 1) * d, yBar, (x - 1) * d,
                        yBar, (b - 1) * d, core, scratch);
            }
        }
        System.arraycopy(kbar, (k - 1) * d, cbarT, 0, d);
        ckTranspose(epoch, y, cbarT, yBar, core, scratch);
    }

    private void ckTranspose(int epoch, double[] y, double[] cbar, double[] yBar,
                             MultiTypeBirthDeathLikelihood core, double[][][] scratch) {
        final int k = clusterThreshold;
        double[] tailsT = scratch[CLUSTER_ROWS][CLUSTER_TAILS], tailsBar = scratch[CLUSTER_ROWS][CLUSTER_TAILS_BAR];
        double[] cumT = scratch[CLUSTER_ROWS][CLUSTER_CUM];
        boolean any = false;
        for (double v : cbar) if (v != 0.0) { any = true; break; }
        if (!any) return;
        int hAt = (k - 1) * d;
        System.arraycopy(y, hAt, tailsT, (k - 1) * d, d);
        for (int m = k - 1; m >= 1; m--) {
            int to = (m - 1) * d, from = m * d, g = (m - 1) * d;
            for (int i = 0; i < d; i++) tailsT[to + i] = tailsT[from + i] + y[g + i];
        }
        Arrays.fill(tailsBar, 0.0);
        birthProductTranspose(epoch, cbar, 0, tailsT, (k - 2) * d, tailsT, 0, tailsBar, (k - 2) * d, tailsBar, 0,
                core, scratch);
        for (int a = 1; a <= k - 2; a++) {
            birthProductTranspose(epoch, cbar, 0, y, (a - 1) * d, tailsT, (k - a - 1) * d, yBar, (a - 1) * d,
                    tailsBar, (k - a - 1) * d, core, scratch);
        }
        double[] cum = cumT;
        Arrays.fill(cum, 0.0);
        for (int n = 1; n <= k - 1; n++) {
            int tAt = (n - 1) * d;
            for (int i = 0; i < d; i++) {
                cum[i] += tailsBar[tAt + i];
                yBar[tAt + i] += cum[i];
            }
        }
        for (int i = 0; i < d; i++) yBar[hAt + i] += cum[i] + tailsBar[hAt + i];
    }

    private void birthProductTranspose(int epoch, double[] c, int cAt, double[] u, int uAt, double[] v, int vAt,
                                       double[] uBar, int uBarAt, double[] vBar, int vBarAt,
                                       MultiTypeBirthDeathLikelihood core, double[][][] scratch) {
        double[] lv = scratch[CLUSTER_ROWS][CLUSTER_LV], weighted = scratch[CLUSTER_ROWS][CLUSTER_WEIGHTED];
        boolean clado = isCladogenetic();
        birth(epoch, v, vAt, lv);
        for (int i = 0; i < d; i++) {
            double ci = c[cAt + i];
            weighted[i] = ci * u[uAt + i];
            uBar[uBarAt + i] += ci * lv[i];
        }
        double[] lambda = getBirthRates(epoch);
        for (int j = 0; j < d; j++) {
            double s = lambda[j] * weighted[j];
            if (clado) {
                double[] column = getBDiagonal(epoch, j);
                for (int i = 0; i < d; i++) {
                    if (i != j) s += column[i] * weighted[i];
                }
            }
            vBar[vBarAt + j] += s;
        }
        int birthAt = core.birthIndex(epoch, 0);
        int crossAt = clado && d > 1 ? core.crossIndex(epoch, 0, 1) : 0;
        double[] rates = null;
        for (int i = 0; i < d; i++, crossAt += d - 1) {
            double wi = weighted[i];
            if (wi == 0.0) continue;
            if (rates == null) rates = core.directRates();
            rates[birthAt + i] += wi * v[vAt + i];
            if (clado) {
                int at = crossAt;
                for (int j = 0; j < d; j++) {
                    if (j != i) rates[at++] += wi * v[vAt + j];
                }
            }
        }
    }

    private static final int STEM_TABLE = 0, STEM_PI = 1, STEM_RATE = 2, STEM_WINDOW = 3, STEM_KEY = 4,
            STEM_VALID = 5, STEM_CELLS = 6, STEM_NODE = 7, STEM_EPOCH = 8, STEM_STEP = 9, STEM_U = 10,
            STEM_LOG_SCALE = 11, STEM_RHO = 12, STEM_SOURCE = 13, STEM_E_HIGH = 14, STEM_E_MID = 15, STEM_E_LOW = 16,
            STEM_SHIFT_HIGH = 17, STEM_SHIFT_MID = 18, STEM_SHIFT_LOW = 19, STEM_W1 = 20, STEM_W2 = 21, STEM_W3 = 22,
            STEM_W4 = 23, STEM_SLOTS = 24;

    Object[] stemWeight(double[][] mix, double[] rate, double windowStart, double windowEnd) {
        double[] key = stemKey(mix, rate, windowStart, windowEnd);
        synchronized (stemLock) {
            if (stemNewest != null && sameBits((double[]) stemNewest[STEM_KEY], key)) {
                return stemNewest;
            }
            if (stemOlder != null && sameBits((double[]) stemOlder[STEM_KEY], key)) {
                Object[] swap = stemNewest;
                stemNewest = stemOlder;
                stemOlder = swap;
                return stemNewest;
            }
            Object[] built = buildStemWeight(mix, rate, windowStart, windowEnd, key);
            stemOlder = stemNewest;
            stemNewest = built;
            return built;
        }
    }

    void keepStemWeight(double[][] mix, double[] rate, double windowStart, double windowEnd) {
        double[] key = stemKey(mix, rate, windowStart, windowEnd);
        synchronized (stemLock) {
            if (stemNewest != null && sameBits((double[]) stemNewest[STEM_KEY], key)) {
                stemOlder = null;
            } else if (stemOlder != null && sameBits((double[]) stemOlder[STEM_KEY], key)) {
                stemNewest = stemOlder;
                stemOlder = null;
            }
        }
    }

    static boolean sameStem(Object[] a, Object[] b) {
        if (a == b) return true;
        if (a == null || b == null || a[STEM_TABLE] != b[STEM_TABLE]) return false;
        return sameBits((double[]) a[STEM_KEY], (double[]) b[STEM_KEY]);
    }

    Object[] buildStemWeight(double[][] mix, double[] rate, double windowStart, double windowEnd) {
        return buildStemWeight(mix, rate, windowStart, windowEnd, stemKey(mix, rate, windowStart, windowEnd));
    }

    private Object[] buildStemWeight(double[][] mix, double[] rate, double windowStart, double windowEnd,
                                     double[] key) {
        int E = rate.length;
        int types = mix[0].length;
        double[][] pi = new double[E][types];
        boolean inRules = windowEnd >= 0.0 && windowEnd < windowStart;
        for (int e = 0; e < E; e++) {
            double[] raw = mix[mix.length == 1 ? 0 : e];
            double sum = 0.0;
            for (int i = 0; i < types; i++) {
                if (!(raw[i] >= 0.0) || Double.isInfinite(raw[i])) inRules = false;
                sum += raw[i];
            }
            if (!(sum > 0.0) || Double.isInfinite(sum)) inRules = false;
            for (int i = 0; i < types; i++) pi[e][i] = raw[i] / sum;
        }
        for (int e = 0; e < E; e++) {
            if (!(rate[e] >= 0.0) || Double.isInfinite(rate[e])) inRules = false;
        }
        Object[] stem = new Object[STEM_SLOTS];
        stem[STEM_TABLE] = this;
        stem[STEM_PI] = pi;
        stem[STEM_RATE] = rate.clone();
        stem[STEM_WINDOW] = new double[]{windowStart, windowEnd};
        stem[STEM_KEY] = key;
        boolean valid = inRules && windowStart <= getMaxAge() && E == getEpochCount() && types == d;
        stem[STEM_VALID] = valid;
        if (!valid) {
            stem[STEM_CELLS] = 0;
            return stem;
        }
        double[] node = stemGrid(windowStart, windowEnd);
        int K = node.length - 1;
        stem[STEM_CELLS] = K;
        stem[STEM_NODE] = node;
        stem[STEM_EPOCH] = new int[K];
        stem[STEM_STEP] = new double[K];
        stem[STEM_U] = new double[K + 1][d];
        stem[STEM_LOG_SCALE] = new double[K + 1];
        stem[STEM_RHO] = new double[K];
        stem[STEM_SOURCE] = new double[K][d];
        stem[STEM_E_HIGH] = new double[K][];
        stem[STEM_E_MID] = new double[K][d];
        stem[STEM_E_LOW] = new double[K][d];
        stem[STEM_SHIFT_HIGH] = new double[K][];
        stem[STEM_SHIFT_MID] = new double[K][d];
        stem[STEM_SHIFT_LOW] = new double[K][d];
        stem[STEM_W1] = new double[K][];
        stem[STEM_W2] = new double[K][d];
        stem[STEM_W3] = new double[K][d];
        stem[STEM_W4] = new double[K][d];
        stemForward(stem);
        return stem;
    }

    static MultiTypeBirthDeathFlowTable stemTable(Object[] stem) {
        return (MultiTypeBirthDeathFlowTable) stem[STEM_TABLE];
    }

    private static double[] stemKey(double[][] mix, double[] rate, double windowStart, double windowEnd) {
        int E = rate.length;
        int types = mix[0].length;
        double[] key = new double[E * types + E + 2];
        int at = 0;
        for (int e = 0; e < E; e++) {
            double[] raw = mix[mix.length == 1 ? 0 : e];
            for (int i = 0; i < types; i++) key[at++] = raw[i];
        }
        for (int e = 0; e < E; e++) key[at++] = rate[e];
        key[at++] = windowStart;
        key[at] = windowEnd;
        return key;
    }

    private static boolean sameBits(double[] a, double[] b) {
        if (a.length != b.length) return false;
        for (int i = 0; i < a.length; i++) {
            if (Double.doubleToLongBits(a[i]) != Double.doubleToLongBits(b[i])) return false;
        }
        return true;
    }

    private double[] stemGrid(double windowStart, double windowEnd) {
        int below = 0;
        int G = getGridSize();
        while (below <= G && getNodeAge(below) < windowStart) below++;
        boolean addEnd = windowEnd > 0.0 && windowEnd < windowStart;
        if (addEnd) {
            for (int n = 0; n < below; n++) {
                if (getNodeAge(n) == windowEnd) { addEnd = false; break; }
            }
        }
        double[] out = new double[below + 1 + (addEnd ? 1 : 0)];
        int at = 0;
        for (int n = 0; n < below; n++) {
            double a = getNodeAge(n);
            if (addEnd && windowEnd < a) {
                out[at++] = windowEnd;
                addEnd = false;
            }
            out[at++] = a;
        }
        if (addEnd) out[at++] = windowEnd;
        out[at] = windowStart;
        return out;
    }

    private void stemForward(Object[] stem) {
        final int K = (Integer) stem[STEM_CELLS];
        double[] node = (double[]) stem[STEM_NODE];
        int[] epoch = (int[]) stem[STEM_EPOCH];
        double[] step = (double[]) stem[STEM_STEP];
        double[][] source = (double[][]) stem[STEM_SOURCE];
        double[] logScale = (double[]) stem[STEM_LOG_SCALE];
        double[] rate = (double[]) stem[STEM_RATE];
        double[][] pi = (double[][]) stem[STEM_PI];
        double windowEnd = ((double[]) stem[STEM_WINDOW])[1];
        double[][] u = (double[][]) stem[STEM_U];
        double[][] w1 = (double[][]) stem[STEM_W1], w2 = (double[][]) stem[STEM_W2],
                w3 = (double[][]) stem[STEM_W3], w4 = (double[][]) stem[STEM_W4];
        double[][] eHigh = (double[][]) stem[STEM_E_HIGH], eMid = (double[][]) stem[STEM_E_MID],
                eLow = (double[][]) stem[STEM_E_LOW];
        double[][] shiftHigh = (double[][]) stem[STEM_SHIFT_HIGH], shiftMid = (double[][]) stem[STEM_SHIFT_MID],
                shiftLow = (double[][]) stem[STEM_SHIFT_LOW];
        double[] rho = (double[]) stem[STEM_RHO];
        double[] g1 = new double[d], g2 = new double[d], g3 = new double[d], g4 = new double[d];
        double[] wt = new double[d];
        for (int k = K - 1; k >= 0; k--) {
            double lo = node[k], hi = node[k + 1];
            double h = hi - lo;
            double mid = 0.5 * (lo + hi);
            int e = getEpochIndex(mid);
            epoch[k] = e;
            step[k] = h;
            double[] sc = source[k];
            if (lo >= windowEnd) {
                double scale = Math.exp(-logScale[k + 1]);
                double r = rate[e];
                double[] mix = pi[e];
                for (int i = 0; i < d; i++) sc[i] = r * mix[i] * scale;
            }
            stemReadStages(stem, k, e, lo, mid, hi);

            double[] W1 = u[k + 1], W2 = w2[k], W3 = w3[k], W4 = w4[k];
            w1[k] = W1;
            stemTransposed(e, eHigh[k], shiftHigh[k], W1, sc, g1);
            for (int i = 0; i < d; i++) W2[i] = W1[i] + 0.5 * h * g1[i];
            stemTransposed(e, eMid[k], shiftMid[k], W2, sc, g2);
            for (int i = 0; i < d; i++) W3[i] = W1[i] + 0.5 * h * g2[i];
            stemTransposed(e, eMid[k], shiftMid[k], W3, sc, g3);
            for (int i = 0; i < d; i++) W4[i] = W1[i] + h * g3[i];
            stemTransposed(e, eLow[k], shiftLow[k], W4, sc, g4);
            double norm = 0.0;
            for (int i = 0; i < d; i++) {
                wt[i] = W1[i] + h / 6.0 * (g1[i] + 2.0 * g2[i] + 2.0 * g3[i] + g4[i]);
                norm += Math.abs(wt[i]);
            }
            double r = norm == 0.0 ? 1.0 : norm;
            rho[k] = r;
            for (int i = 0; i < d; i++) u[k][i] = wt[i] / r;
            logScale[k] = logScale[k + 1] + Math.log(r);
        }
    }

    private void stemReadStages(Object[] stem, int k, int e, double lo, double mid, double hi) {
        final int cellCount = (Integer) stem[STEM_CELLS];
        int[] epoch = (int[]) stem[STEM_EPOCH];
        double[][] eHigh = (double[][]) stem[STEM_E_HIGH], eMid = (double[][]) stem[STEM_E_MID],
                eLow = (double[][]) stem[STEM_E_LOW];
        double[][] shiftHigh = (double[][]) stem[STEM_SHIFT_HIGH], shiftMid = (double[][]) stem[STEM_SHIFT_MID],
                shiftLow = (double[][]) stem[STEM_SHIFT_LOW];
        if (k + 1 < cellCount) {
            eHigh[k] = eLow[k + 1];
            if (epoch[k + 1] == e) {
                shiftHigh[k] = shiftLow[k + 1];
            } else {
                shiftHigh[k] = new double[d];
                generatorShift(e, eHigh[k], shiftHigh[k]);
            }
        } else {
            eHigh[k] = new double[d];
            shiftHigh[k] = new double[d];
            getExtinctionHermite(hi, eHigh[k]);
            generatorShift(e, eHigh[k], shiftHigh[k]);
        }
        getExtinctionHermite(mid, eMid[k]);
        getExtinctionHermite(lo, eLow[k]);
        generatorShift(e, eMid[k], shiftMid[k]);
        generatorShift(e, eLow[k], shiftLow[k]);
    }

    private void stemTransposed(int epoch, double[] e, double[] shift, double[] x, double[] s, double[] out) {
        applyGeneratorTransposed(epoch, e, shift, x, out);
        for (int i = 0; i < d; i++) out[i] += s[i];
    }

    double[] readStemWeight(Object[] stem, double age, double[] normOut) {
        boolean valid = (Boolean) stem[STEM_VALID];
        double windowStart = ((double[]) stem[STEM_WINDOW])[0];
        double[] node = (double[]) stem[STEM_NODE];
        double[] step = (double[]) stem[STEM_STEP];
        if (!valid || !(age < windowStart)) return null;
        int k = stemCellOf(stem, age);
        double h = step[k];
        double theta = (age - node[k]) / h;
        if (theta < 0.0) theta = 0.0;
        double[] out = new double[d];
        double[] L = new double[d], H = new double[d], SL = new double[d], SH = new double[d];
        stemEnds(stem, k, L, H);
        stemSlopes(stem, k, L, H, SL, SH);
        double[] w = new double[4];
        hermiteWeights(theta, w);
        double norm = 0.0;
        for (int i = 0; i < d; i++) {
            out[i] = w[0] * L[i] + w[1] * H[i] + h * (w[2] * SL[i] + w[3] * SH[i]);
            norm += Math.abs(out[i]);
        }
        if (!(norm > 0.0) || Double.isInfinite(norm)) return null;
        for (int i = 0; i < d; i++) out[i] /= norm;
        normOut[0] = norm;
        return out;
    }

    private static int stemCellOf(Object[] stem, double age) {
        final int cellCount = (Integer) stem[STEM_CELLS];
        double[] node = (double[]) stem[STEM_NODE];
        int low = 0, high = cellCount - 1;
        while (low < high) {
            int middle = (low + high + 1) >>> 1;
            if (node[middle] <= age) low = middle; else high = middle - 1;
        }
        return low;
    }

    private void stemEnds(Object[] stem, int k, double[] L, double[] H) {
        double[] rho = (double[]) stem[STEM_RHO];
        double[][] u = (double[][]) stem[STEM_U];
        for (int i = 0; i < d; i++) {
            L[i] = rho[k] * u[k][i];
            H[i] = u[k + 1][i];
        }
    }

    private void stemSlopes(Object[] stem, int k, double[] L, double[] H, double[] SL, double[] SH) {
        int[] epoch = (int[]) stem[STEM_EPOCH];
        double[][] source = (double[][]) stem[STEM_SOURCE];
        double[][] eHigh = (double[][]) stem[STEM_E_HIGH], eLow = (double[][]) stem[STEM_E_LOW];
        double[][] shiftHigh = (double[][]) stem[STEM_SHIFT_HIGH], shiftLow = (double[][]) stem[STEM_SHIFT_LOW];
        int e = epoch[k];
        stemTransposed(e, eLow[k], shiftLow[k], L, source[k], SL);
        stemTransposed(e, eHigh[k], shiftHigh[k], H, source[k], SH);
        for (int i = 0; i < d; i++) {
            SL[i] = -SL[i];
            SH[i] = -SH[i];
        }
    }

    static void stemSeed(double[] prior, double norm, double[] density, double[] normaliser, double[] out) {
        double[] w = prior;
        int d = w.length;
        double wd = 0.0, wn = 0.0;
        for (int i = 0; i < d; i++) {
            wd += w[i] * density[i];
            wn += w[i] * normaliser[i];
        }
        for (int i = 0; i < d; i++) out[i] = (density[i] / wd - normaliser[i] / wn) / norm;
    }

    void sweepStemWeight(Object[] stem, double[] ages, double[][] seeds, MultiTypeBirthDeathLikelihood core) {
        if (stem[STEM_TABLE] != this) throw new IllegalArgumentException("a stem weight of another flow table");
        final int K = (Integer) stem[STEM_CELLS];
        boolean valid = (Boolean) stem[STEM_VALID];
        double[] node = (double[]) stem[STEM_NODE];
        int[] epoch = (int[]) stem[STEM_EPOCH];
        double[] step = (double[]) stem[STEM_STEP];
        double[] rho = (double[]) stem[STEM_RHO];
        double[][] w1 = (double[][]) stem[STEM_W1], w2 = (double[][]) stem[STEM_W2],
                w3 = (double[][]) stem[STEM_W3], w4 = (double[][]) stem[STEM_W4];
        double[][] eHigh = (double[][]) stem[STEM_E_HIGH], eMid = (double[][]) stem[STEM_E_MID],
                eLow = (double[][]) stem[STEM_E_LOW];
        double[][] shiftHigh = (double[][]) stem[STEM_SHIFT_HIGH], shiftMid = (double[][]) stem[STEM_SHIFT_MID],
                shiftLow = (double[][]) stem[STEM_SHIFT_LOW];
        if (!valid) return;
        boolean anySeed = false;
        for (int c = 0; c < seeds.length && !anySeed; c++) {
            if (seeds[c] == null) continue;
            for (double g : seeds[c]) if (g != 0.0) { anySeed = true; break; }
        }
        if (!anySeed) return;
        double[] ubar = new double[(K + 1) * d];
        double[] L = new double[d], H = new double[d];
        double[] sigmaL = new double[d], sigmaH = new double[d], minus = new double[d], tmp = new double[d];
        double[] w = new double[4];
        int lowest = K;

        for (int c = 0; c < seeds.length; c++) {
            if (seeds[c] == null) continue;
            double[] g = seeds[c];
            int k = stemCellOf(stem, ages[c]);
            if (k < lowest) lowest = k;
            int e = epoch[k];
            double h = step[k];
            double theta = (ages[c] - node[k]) / h;
            if (theta < 0.0) theta = 0.0;
            hermiteWeights(theta, w);
            stemEnds(stem, k, L, H);
            for (int i = 0; i < d; i++) {
                sigmaL[i] = h * w[2] * g[i];
                sigmaH[i] = h * w[3] * g[i];
            }
            applyGenerator(e, eLow[k], shiftLow[k], sigmaL, tmp);
            for (int i = 0; i < d; i++) ubar[k * d + i] += rho[k] * (w[0] * g[i] - tmp[i]);
            applyGenerator(e, eHigh[k], shiftHigh[k], sigmaH, tmp);
            for (int i = 0; i < d; i++) ubar[(k + 1) * d + i] += w[1] * g[i] - tmp[i];
            for (int i = 0; i < d; i++) minus[i] = -sigmaL[i];
            core.scatter(e, node[k], 1.0, eLow[k], L, minus);
            for (int i = 0; i < d; i++) minus[i] = -sigmaH[i];
            core.scatter(e, node[k + 1], 1.0, eHigh[k], H, minus);
        }

        double[] wbar = new double[d], g1b = new double[d], g2b = new double[d], g3b = new double[d],
                g4b = new double[d], w1b = new double[d], w2b = new double[d], w3b = new double[d], w4b = new double[d];
        double[] atLow = new double[READ_SIZE];
        double[] atMid = new double[READ_SIZE];
        double[] atHigh = new double[READ_SIZE];
        int lowAt = -1;
        for (int k = lowest; k < K; k++) {
            int e = epoch[k];
            double h = step[k];
            double lo = node[k], hi = node[k + 1], mid = 0.5 * (lo + hi);
            boolean any = false;
            for (int i = 0; i < d; i++) {
                wbar[i] = ubar[k * d + i] / rho[k];
                if (wbar[i] != 0.0) any = true;
            }
            if (!any) continue;
            if (lowAt != k) locate(lo, atLow);
            locate(mid, atMid);
            locate(hi, atHigh);
            for (int i = 0; i < d; i++) g4b[i] = h / 6.0 * wbar[i];
            applyGenerator(e, eLow[k], shiftLow[k], g4b, w4b);
            core.scatter(e, atLow, 1.0, eLow[k], w4[k], g4b);
            for (int i = 0; i < d; i++) {
                w1b[i] = w4b[i];
                g3b[i] = h / 3.0 * wbar[i] + h * w4b[i];
            }
            applyGenerator(e, eMid[k], shiftMid[k], g3b, w3b);
            core.scatter(e, atMid, 1.0, eMid[k], w3[k], g3b);
            for (int i = 0; i < d; i++) {
                w1b[i] += w3b[i];
                g2b[i] = h / 3.0 * wbar[i] + 0.5 * h * w3b[i];
            }
            applyGenerator(e, eMid[k], shiftMid[k], g2b, w2b);
            core.scatter(e, atMid, 1.0, eMid[k], w2[k], g2b);
            for (int i = 0; i < d; i++) {
                w1b[i] += w2b[i];
                g1b[i] = h / 6.0 * wbar[i] + 0.5 * h * w2b[i];
            }
            applyGenerator(e, eHigh[k], shiftHigh[k], g1b, tmp);
            core.scatter(e, atHigh, 1.0, eHigh[k], w1[k], g1b);
            double[] swap = atLow;
            atLow = atHigh;
            atHigh = swap;
            lowAt = k + 1;
            for (int i = 0; i < d; i++) {
                w1b[i] += tmp[i] + wbar[i];
                ubar[(k + 1) * d + i] += w1b[i];
            }
        }
    }

    int blockForLower(double age) {
        int b = 0;
        while (b + 1 < blockCount && blockStart[b + 1] <= age) b++;
        return b;
    }

    int blockForUpper(double age) {
        int b = 0;
        while (b + 1 < blockCount && blockEnd[b] < age) b++;
        return b;
    }

    double blockStart(int block) {
        return blockStart[block];
    }

    double blockEnd(int block) {
        return blockEnd[block];
    }

    int blockEpoch(int block) {
        return blockEpoch[block];
    }

    double[][] newReadWeights() {
        return new double[2][derivatives + 1];
    }

    void readForward(int block, double age, double[] x, double[] out, double[][] weights) {
        int cell = locateInBlock(block, age, weights);
        read(f, cell, weights, x, out);
    }

    void readInverse(int block, double age, double[] in, double[] out, double[][] weights) {
        int cell = locateInBlock(block, age, weights);
        read(g, cell, weights, in, out);
    }

    private int lastNode(int block) {
        return blockFirstNode[block] + blockCells[block];
    }

    private int locateInBlock(int block, double age, double[][] weights) {
        double h = blockStep[block];
        double x = (age - blockStart[block]) / h;
        int cells = blockCells[block];
        int cell = (int) Math.floor(x);
        if (cell < 0) cell = 0;
        if (cell > cells - 1) cell = cells - 1;
        double theta = x - cell;
        if (theta < 0.0) theta = 0.0;
        if (theta > 1.0) theta = 1.0;
        blockWeights(theta, derivatives, weights);
        return blockFirstNode[block] + cell;
    }

    private static void blockWeights(double t, int derivatives, double[][] w) {
        double t2 = t * t;
        double t3 = t2 * t;
        if (derivatives == 1) {
            w[0][0] = 2.0 * t3 - 3.0 * t2 + 1.0;
            w[0][1] = t3 - 2.0 * t2 + t;
            w[1][0] = -2.0 * t3 + 3.0 * t2;
            w[1][1] = t3 - t2;
            return;
        }
        double t4 = t3 * t;
        double t5 = t4 * t;
        w[0][0] = 1.0 - 10.0 * t3 + 15.0 * t4 - 6.0 * t5;
        w[0][1] = t - 6.0 * t3 + 8.0 * t4 - 3.0 * t5;
        w[0][2] = 0.5 * (t2 - 3.0 * t3 + 3.0 * t4 - t5);
        w[1][0] = 10.0 * t3 - 15.0 * t4 + 6.0 * t5;
        w[1][1] = -4.0 * t3 + 7.0 * t4 - 3.0 * t5;
        w[1][2] = 0.5 * (t3 - 2.0 * t4 + t5);
    }

    private void read(double[][][] tab, int cell, double[][] w, double[] in, double[] out) {
        for (int i = 0; i < d; i++) out[i] = 0.0;
        for (int s = 0; s < 2; s++) {
            for (int k = 0; k <= derivatives; k++) {
                double weight = w[s][k];
                if (weight == 0.0) continue;
                double[] mat = tab[k][cell + s];
                // Four rows at a time, sharing each in[l] load. Every row still accumulates its
                // own dot product over ascending l, so the result is bit-for-bit what the plain
                // loop below produces; what changes is that the four chains are independent, so
                // they are not serialised on one FMA latency.
                int rows = d & ~3;
                for (int i = 0; i < rows; i += 4) {
                    int r0 = i * d, r1 = r0 + d, r2 = r1 + d, r3 = r2 + d;
                    double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0;
                    for (int l = 0; l < d; l++) {
                        double x = in[l];
                        a0 += mat[r0 + l] * x;
                        a1 += mat[r1 + l] * x;
                        a2 += mat[r2 + l] * x;
                        a3 += mat[r3 + l] * x;
                    }
                    out[i] += weight * a0;
                    out[i + 1] += weight * a1;
                    out[i + 2] += weight * a2;
                    out[i + 3] += weight * a3;
                }
                for (int i = rows; i < d; i++) {
                    int row = i * d;
                    double sum = 0.0;
                    for (int l = 0; l < d; l++) sum += mat[row + l] * in[l];
                    out[i] += weight * sum;
                }
            }
        }
    }

    private void readTransposedAndDeposit(double[][][] tab, double[][][] bar, int offset, int cell, double[][] w,
                                          double[] in, double[] right, double[] out) {
        for (int l = 0; l < d; l++) out[l] = 0.0;
        for (int s = 0; s < 2; s++) {
            for (int k = 0; k <= derivatives; k++) {
                double weight = w[s][k];
                if (weight == 0.0) continue;
                double[] mat = tab[k][cell + s];
                double[] acc = bar[offset + k][cell + s];
                for (int i = 0; i < d; i++) {
                    double ui = weight * in[i];
                    if (ui == 0.0) continue;
                    int row = i * d;
                    for (int l = 0; l < d; l++) {
                        out[l] += mat[row + l] * ui;
                        acc[row + l] += ui * right[l];
                    }
                }
            }
        }
    }

    private void addOuter(double[] target, double weight, double[] left, double[] right) {
        for (int i = 0; i < d; i++) {
            double li = weight * left[i];
            if (li == 0.0) continue;
            int row = i * d;
            for (int l = 0; l < d; l++) target[row + l] += li * right[l];
        }
    }

    private void multiplyVector(double[] mat, double[] in, double[] out) {
        for (int i = 0; i < d; i++) {
            int row = i * d;
            double sum = 0.0;
            for (int l = 0; l < d; l++) sum += mat[row + l] * in[l];
            out[i] = sum;
        }
    }

    private void multiplyTransposedVector(double[] mat, double[] in, double[] out) {
        for (int l = 0; l < d; l++) out[l] = 0.0;
        for (int i = 0; i < d; i++) {
            double ui = in[i];
            if (ui == 0.0) continue;
            int row = i * d;
            for (int l = 0; l < d; l++) out[l] += mat[row + l] * ui;
        }
    }

    private void multiplyTransposedFirst(double[] a, double[] b, double[] out) {
        multiplyTransposedFirst(a, b, out, d);
    }

    private void multiplyTransposedLeft(double[] a, double[] b, double[] out) {
        multiplyTransposedLeft(a, b, out, d);
    }

    private static void multiplyTransposedFirst(double[] a, double[] b, double[] out, int dim) {
        Arrays.fill(out, 0, dim * dim, 0.0);
        for (int k = 0; k < dim; k++) {
            int krow = k * dim;
            for (int i = 0; i < dim; i++) {
                double aki = a[krow + i];
                if (aki == 0.0) continue;
                int row = i * dim;
                for (int j = 0; j < dim; j++) out[row + j] += aki * b[krow + j];
            }
        }
    }

    private static void multiplyTransposedLeft(double[] a, double[] b, double[] out, int dim) {
        for (int i = 0; i < dim; i++) {
            int arow = i * dim;
            for (int j = 0; j < dim; j++) {
                int brow = j * dim;
                double sum = 0.0;
                for (int k = 0; k < dim; k++) sum += a[arow + k] * b[brow + k];
                out[arow + j] = sum;
            }
        }
    }

    private void multiplySlopeLeft(double[] slope, double[] b, double[] out) {
        if (!slopeDiagonal) {
            multiply(slope, b, out, d);
            return;
        }
        for (int i = 0; i < d; i++) {
            double s = slope[i * d + i];
            int row = i * d;
            for (int j = 0; j < d; j++) out[row + j] = s * b[row + j];
        }
    }

    private void multiplySlopeRight(double[] a, double[] slope, double[] out) {
        if (!slopeDiagonal) {
            multiply(a, slope, out, d);
            return;
        }
        for (int i = 0; i < d; i++) {
            int row = i * d;
            for (int j = 0; j < d; j++) out[row + j] = a[row + j] * slope[j * d + j];
        }
    }

    private static void multiply(double[] a, double[] b, double[] out, int dim) {
        for (int i = 0; i < dim; i++) {
            int row = i * dim;
            for (int j = 0; j < dim; j++) out[row + j] = 0.0;
            for (int k = 0; k < dim; k++) {
                double aik = a[row + k];
                if (aik == 0.0) continue;
                int brow = k * dim;
                for (int j = 0; j < dim; j++) out[row + j] += aik * b[brow + j];
            }
        }
    }

    private static void flatten(double[][] in, double[] out) {
        int dim = in.length;
        for (int i = 0; i < dim; i++) System.arraycopy(in[i], 0, out, i * dim, dim);
    }

    private static void unflatten(double[] in, double[][] out) {
        int dim = out.length;
        for (int i = 0; i < dim; i++) System.arraycopy(in, i * dim, out[i], 0, dim);
    }

    private static void setIdentity(double[] out) {
        int dim = (int) Math.round(Math.sqrt(out.length));
        Arrays.fill(out, 0.0);
        for (int i = 0; i < dim; i++) out[i * dim + i] = 1.0;
    }

    private static void scaleInto(double[] in, double factor, double[] out) {
        for (int k = 0; k < in.length; k++) out[k] = factor * in[k];
    }

    private static double oneNorm(double[] a, int dim) {
        double max = 0.0;
        for (int j = 0; j < dim; j++) {
            double sum = 0.0;
            for (int i = 0; i < dim; i++) sum += Math.abs(a[i * dim + j]);
            if (sum > max) max = sum;
        }
        return max;
    }
}
