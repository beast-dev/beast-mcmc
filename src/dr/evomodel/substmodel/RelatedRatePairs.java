/*
 * RelatedRatePairs.java
 *
 * Copyright © 2002-2026 the BEAST Development Team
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
 * BEAST is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with BEAST; if not, write to the
 * Free Software Foundation, Inc., 51 Franklin St, Fifth Floor,
 * Boston, MA  02110-1301  USA
 */

package dr.evomodel.substmodel;

import dr.inference.operators.ListedPairSwapOperator;

import java.util.ArrayList;
import java.util.List;

/**
 * Pairs of related rates of an asymmetric CTMC that a listedPairSwapOperator should swap, from the posterior mean rates
 * of earlier runs.
 * <p>
 * The K(K - 1) rates follow ComplexSubstitutionModel: the upper triangle row by row (i to j, i &lt; j), then the same
 * pairs reversed. Rates i to j and k to l are related if one is the reverse of the other, or they share a source
 * (i = k) or a target (j = l). A rate is active if its mean is at least the threshold in at least one run; every
 * related pair of active rates is listed.
 *
 * @author Marc A. Suchard
 */
public class RelatedRatePairs implements ListedPairSwapOperator.PairList {

    private final int stateCount;
    private final int[] pairs; // one-based, pair p is (pairs[2p], pairs[2p + 1]), first < second
    private final int activeCount;

    /**
     * @param meanRates one array of posterior mean rates per run, each of length K(K - 1)
     */
    public RelatedRatePairs(List<double[]> meanRates, double threshold) {

        int dimension = meanRates.get(0).length;
        this.stateCount = stateCount(dimension);

        boolean[] active = new boolean[dimension];
        for (double[] means : meanRates) {
            if (means.length != dimension) {
                throw new IllegalArgumentException("Runs have " + dimension + " and " + means.length + " rates");
            }
            for (int k = 0; k < dimension; ++k) {
                active[k] |= means[k] >= threshold;
            }
        }

        int[][] ends = rateEnds(stateCount);

        List<Integer> activeRates = new ArrayList<>();
        for (int r = 0; r < dimension; ++r) {
            if (active[r]) {
                activeRates.add(r);
            }
        }
        this.activeCount = activeRates.size();

        List<Integer> list = new ArrayList<>();
        for (int x = 0; x < activeRates.size(); ++x) {
            for (int y = x + 1; y < activeRates.size(); ++y) {
                int a = activeRates.get(x);
                int b = activeRates.get(y);
                if (related(a, b, ends)) {
                    list.add(a + 1);
                    list.add(b + 1);
                }
            }
        }
        this.pairs = new int[list.size()];
        for (int p = 0; p < pairs.length; ++p) {
            pairs[p] = list.get(p);
        }
    }

    /**
     * @return K, where dimension = K(K - 1)
     */
    public static int stateCount(int dimension) {
        int k = (int) Math.round((1.0 + Math.sqrt(1.0 + 4.0 * dimension)) / 2.0);
        if (k * (k - 1) != dimension) {
            throw new IllegalArgumentException(dimension + " rates is not K(K - 1) for an asymmetric CTMC");
        }
        return k;
    }

    /**
     * @return {from, to}: the zero-based source and target state of each zero-based rate index
     */
    public static int[][] rateEnds(int stateCount) {
        int dimension = stateCount * (stateCount - 1);
        int[] from = new int[dimension];
        int[] to = new int[dimension];
        int upper = dimension / 2;
        int k = 0;
        for (int i = 0; i < stateCount - 1; ++i) {
            for (int j = i + 1; j < stateCount; ++j) {
                from[k] = i;
                to[k] = j;
                from[upper + k] = j;
                to[upper + k] = i;
                ++k;
            }
        }
        return new int[][]{from, to};
    }

    /**
     * @return whether distinct rates a and b are reverses of each other, or share a source or a target
     */
    public static boolean related(int a, int b, int[][] ends) {
        int[] from = ends[0];
        int[] to = ends[1];
        boolean reverse = from[a] == to[b] && to[a] == from[b];
        return reverse || from[a] == from[b] || to[a] == to[b];
    }

    @Override
    public int[] getPairs() {
        return pairs.clone();
    }

    public int getActiveCount() {
        return activeCount;
    }

    public int getStateCount() {
        return stateCount;
    }

    public String getPairString() {
        StringBuilder sb = new StringBuilder();
        for (int p = 0; p < pairs.length; ++p) {
            sb.append(p > 0 ? " " : "").append(pairs[p]);
        }
        return sb.toString();
    }
}
