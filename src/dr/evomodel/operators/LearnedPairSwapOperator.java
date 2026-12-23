/*
 * LearnedPairSwapOperator.java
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

package dr.evomodel.operators;

import dr.evomodel.substmodel.RelatedRatePairs;
import dr.inference.model.Likelihood;
import dr.inference.model.Model;
import dr.inference.model.Parameter;
import dr.inference.operators.SimpleMCMCOperator;
import dr.math.MathUtils;
import dr.util.Transform;

import java.io.*;
import java.util.*;
import java.util.logging.Logger;

/**
 * Swaps the values at two related rates of an asymmetric CTMC (and at the same two indices of every other parameter
 * given, e.g. local scales), with a list of pairs that the operator learns during the run.
 * <p>
 * Rate k's share is rate(k) / sum of all rates, where rate(k) = transform(value k); the shares do not depend on the
 * overall scale, which can drift while the normalized CTMC and the likelihood stay the same. Related rates (see
 * {@link RelatedRatePairs}) are reverses of each other or share a source or a target.
 * <ol>
 * <li>Calls before the first scan do nothing.</li>
 * <li>At each scan call the operator screens the current state, with no net change: for every on rate a (share
 * &gt;= threshold) whose removal (value 0) lowers the log likelihood by at least {@code relevance}, it tries the swap
 * with every related rate b with share(a) - share(b) &gt;= threshold, and adds the {@code partners} best b to the
 * shortlist, and also the reverse of a (its swaps are rarely accepted, but they are the way between the two
 * directions of a pair of states, which other moves hardly cross).</li>
 * <li>From the first scan to the freeze call, it proposes shortlisted pairs uniformly and scores each by the mean,
 * over its proposals, of the acceptance probability min(1, likelihood ratio) when the pair is open (share gap
 * &gt;= threshold) and 0 otherwise: the chance that a proposal moves an on rate to an off position.</li>
 * <li>At the freeze call it keeps the pairs with score &gt;= {@code minScore} and at least {@code MIN_PROPOSALS}
 * proposals: every such reverse pair, and for every rate screened at a scan, its best other pair. It writes them to
 * {@code pairsFile}, and
 * from then on proposes only them.</li>
 * </ol>
 * The proposal is a swap of all the given parameters at two indices, so the prior ratio is 1 under an exchangeable
 * prior on the (rate, local scale) pairs and the Hastings ratio is 1. Because the list changes before the freeze,
 * states before the freeze are burn-in. If {@code pairsFile} exists when the operator is created (e.g. on resume),
 * its kept pairs are used and nothing is learned.
 *
 * @author Marc A. Suchard
 */
public class LearnedPairSwapOperator extends SimpleMCMCOperator {

    public static final String OPERATOR_NAME = "learnedPairSwapOperator";

    private static final int MIN_PROPOSALS = 5;
    private static final double EVALUATION_TOLERANCE = 1E-6;

    private final Likelihood likelihood;
    private final List<Parameter> parameters; // the first is the rates parameter
    private final Parameter rates;
    private final Transform transform;
    private final double threshold;
    private final double relevance;
    private final int partners;
    private final long[] scanCalls;
    private final long freezeCall;
    private final double minScore;
    private final String pairsFile;
    private final int[][] ends;

    // pair keys a * dimension + b (zero-based, a < b) and their learning statistics
    private final List<Long> shortlist = new ArrayList<>();
    private final Map<Long, Integer> shortlistIndex = new HashMap<>();
    private final List<Integer> proposals = new ArrayList<>();
    private final List<Double> scoreSums = new ArrayList<>();
    private final List<Integer> openCounts = new ArrayList<>();
    private final Set<Integer> screened = new HashSet<>(); // rates screened at a scan

    private int[] kept = null; // zero-based, pair p is (kept[2p], kept[2p + 1]); set once frozen
    private long calls = 0;

    public LearnedPairSwapOperator(Likelihood likelihood, List<Parameter> parameters, Transform transform,
                                   double threshold, double relevance, int partners, long[] scanCalls,
                                   long freezeCall, double minScore, String pairsFile, double weight) {
        super(weight);
        this.likelihood = likelihood;
        this.parameters = parameters;
        this.rates = parameters.get(0);
        this.transform = transform;
        this.threshold = threshold;
        this.relevance = relevance;
        this.partners = partners;
        this.scanCalls = scanCalls;
        this.freezeCall = freezeCall;
        this.minScore = minScore;
        this.pairsFile = pairsFile;
        this.ends = RelatedRatePairs.rateEnds(RelatedRatePairs.stateCount(rates.getDimension()));

        File file = new File(pairsFile);
        if (file.exists()) {
            kept = readPairs(file);
            Logger.getLogger("dr.evomodel").info(getOperatorName() + ": using the " + kept.length / 2 +
                    " learned pairs in " + pairsFile + " (delete the file to learn again)");
        }
    }

    @Override
    public double doOperation() {

        ++calls;

        if (kept == null) {
            for (long scanCall : scanCalls) {
                if (calls == scanCall) {
                    scan();
                    return 0.0;
                }
            }
            if (calls >= freezeCall) {
                freeze();
            }
        }

        boolean learning = kept == null;
        int pair = -1;
        int a, b;
        if (learning) {
            if (shortlist.isEmpty()) {
                return 0.0; // before the first scan
            }
            pair = MathUtils.nextInt(shortlist.size());
            long key = shortlist.get(pair);
            a = (int) (key / rates.getDimension());
            b = (int) (key % rates.getDimension());
        } else {
            if (kept.length == 0) {
                return 0.0;
            }
            int p = MathUtils.nextInt(kept.length / 2);
            a = kept[2 * p];
            b = kept[2 * p + 1];
        }

        boolean open = false;
        if (learning) {
            double[] share = shares();
            open = Math.abs(share[a] - share[b]) >= threshold;
        }

        double before = likelihood.getLogLikelihood(); // known for the current state
        for (Parameter parameter : parameters) {
            double va = parameter.getParameterValue(a);
            double vb = parameter.getParameterValue(b);
            parameter.setParameterValue(a, vb);
            parameter.setParameterValue(b, va);
        }

        double delta;
        try {
            delta = likelihood.getLogLikelihood() - before; // cached for the chain's own evaluation
        } catch (ArithmeticException e) { // e.g. the swapped Q has no usable eigendecomposition
            delta = Double.NEGATIVE_INFINITY;
        }

        if (learning) {
            proposals.set(pair, proposals.get(pair) + 1);
            if (open) {
                scoreSums.set(pair, scoreSums.get(pair) + Math.min(1.0, Math.exp(delta)));
                openCounts.set(pair, openCounts.get(pair) + 1);
            }
        }

        // a -Inf Hastings ratio makes the chain reject without evaluating, and restore the state
        return delta == Double.NEGATIVE_INFINITY ? Double.NEGATIVE_INFINITY : 0.0;
    }

    private double[] shares() {
        int dimension = rates.getDimension();
        double[] share = new double[dimension];
        double total = 0.0;
        for (int k = 0; k < dimension; ++k) {
            double v = rates.getParameterValue(k);
            share[k] = transform == null ? v : transform.transform(v);
            total += share[k];
        }
        for (int k = 0; k < dimension; ++k) {
            share[k] /= total;
        }
        return share;
    }

    // log likelihood change with rate a set to va and rate b to vb (b < 0: only a), leaving the state as it was
    private double tryValues(Model model, double base, int a, double va, int b, double vb) {
        model.storeModelState();
        rates.setParameterValue(a, va);
        if (b >= 0) {
            rates.setParameterValue(b, vb);
        }
        double delta;
        try {
            delta = likelihood.getLogLikelihood() - base;
        } catch (ArithmeticException e) {
            delta = Double.NEGATIVE_INFINITY;
        }
        model.restoreModelState();
        return delta;
    }

    private void scan() {

        long start = System.currentTimeMillis();
        int dimension = rates.getDimension();
        double[] share = shares();
        Model model = likelihood.getModel();
        double base = likelihood.getLogLikelihood();

        int onCount = 0;
        int relevantCount = 0;
        int tried = 0;
        int added = 0;
        for (int a = 0; a < dimension; ++a) {
            if (share[a] < threshold) {
                continue;
            }
            ++onCount;
            double va = rates.getParameterValue(a);
            if (tryValues(model, base, a, 0.0, -1, 0.0) > -relevance) {
                continue; // the likelihood barely depends on rate a
            }
            ++relevantCount;
            screened.add(a);

            List<double[]> candidates = new ArrayList<>(); // {b, delta}
            for (int b = 0; b < dimension; ++b) {
                if (b == a || share[a] - share[b] < threshold || !RelatedRatePairs.related(a, b, ends)) {
                    continue;
                }
                double vb = rates.getParameterValue(b);
                candidates.add(new double[]{b, tryValues(model, base, a, vb, b, va)});
                ++tried;
            }
            candidates.sort((x, y) -> Double.compare(y[1], x[1]));
            for (int i = 0; i < Math.min(partners, candidates.size()); ++i) {
                if (addToShortlist(a, (int) candidates.get(i)[0])) {
                    ++added;
                }
            }
            if (addToShortlist(a, reverse(a))) {
                ++added;
            }
        }

        // the restores must leave the state as it was
        likelihood.makeDirty();
        double check = likelihood.getLogLikelihood();
        if (Math.abs(check - base) > EVALUATION_TOLERANCE) {
            throw new RuntimeException(getOperatorName() + ": log likelihood is " + check +
                    " after the scan at call " + calls + ", not " + base);
        }

        Logger.getLogger("dr.evomodel").info(getOperatorName() + ": scan at call " + calls + ": " + onCount +
                " on rates, " + relevantCount + " that the likelihood depends on, " + tried + " swaps tried, " +
                added + " pairs added, " + shortlist.size() + " on the shortlist, " +
                (System.currentTimeMillis() - start) / 1000 + " s");
    }

    // adds pair (a, b) to the shortlist unless it is there already
    private boolean addToShortlist(int a, int b) {
        long key = (long) Math.min(a, b) * rates.getDimension() + Math.max(a, b);
        if (shortlistIndex.containsKey(key)) {
            return false;
        }
        shortlistIndex.put(key, shortlist.size());
        shortlist.add(key);
        proposals.add(0);
        scoreSums.add(0.0);
        openCounts.add(0);
        return true;
    }

    // the rate in the opposite direction: rates i to j and j to i are half the dimension apart
    private int reverse(int a) {
        int upper = rates.getDimension() / 2;
        return a < upper ? a + upper : a - upper;
    }

    private void freeze() {

        int dimension = rates.getDimension();
        Integer[] order = new Integer[shortlist.size()];
        for (int i = 0; i < order.length; ++i) {
            order[i] = i;
        }
        Arrays.sort(order, (x, y) -> Double.compare(score(y), score(x)));

        List<Integer> keep = new ArrayList<>();
        Set<Integer> covered = new HashSet<>(); // screened rates whose best other pair is kept
        int reverses = 0;
        for (int i : order) {
            long key = shortlist.get(i);
            int a = (int) (key / dimension);
            int b = (int) (key % dimension);
            if (proposals.get(i) < MIN_PROPOSALS || score(i) < minScore) {
                continue;
            }
            if (reverse(a) == b) {
                keep.add(i);
                ++reverses;
            } else if ((screened.contains(a) && !covered.contains(a)) || (screened.contains(b) && !covered.contains(b))) {
                keep.add(i);
                covered.add(a);
                covered.add(b);
            }
        }
        kept = new int[2 * keep.size()];
        for (int p = 0; p < keep.size(); ++p) {
            long key = shortlist.get(keep.get(p));
            kept[2 * p] = (int) (key / dimension);
            kept[2 * p + 1] = (int) (key % dimension);
        }

        try (PrintWriter out = new PrintWriter(new FileWriter(pairsFile))) {
            out.println("# " + getOperatorName() + " pairs learned over " + calls + " calls; dimension " +
                    dimension + "; one-based rates; score = P(an open swap is accepted) per proposal");
            out.println("a\tb\tscore\tproposals\topen\tkept");
            Set<Integer> keepSet = new HashSet<>(keep);
            for (int i : order) {
                long key = shortlist.get(i);
                out.println((key / dimension + 1) + "\t" + (key % dimension + 1) + "\t" + score(i) + "\t" +
                        proposals.get(i) + "\t" + openCounts.get(i) + "\t" + (keepSet.contains(i) ? 1 : 0));
            }
        } catch (IOException e) {
            throw new RuntimeException(getOperatorName() + ": cannot write " + pairsFile + ": " + e.getMessage());
        }

        StringBuilder sb = new StringBuilder();
        for (int x : kept) {
            sb.append(sb.length() > 0 ? " " : "").append(x + 1);
        }
        Logger.getLogger("dr.evomodel").info(getOperatorName() + ": frozen at call " + calls + " with " +
                kept.length / 2 + " of " + shortlist.size() + " shortlisted pairs, " + reverses +
                " of them reverses (written to " + pairsFile + "): " + sb);
    }

    private double score(int i) {
        int n = proposals.get(i);
        return n == 0 ? 0.0 : scoreSums.get(i) / n;
    }

    private int[] readPairs(File file) {
        List<Integer> list = new ArrayList<>();
        try (BufferedReader reader = new BufferedReader(new FileReader(file))) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.startsWith("#") || line.startsWith("a\t") || line.trim().isEmpty()) {
                    continue;
                }
                String[] fields = line.trim().split("\t");
                if (fields[fields.length - 1].equals("1")) {
                    int a = Integer.parseInt(fields[0]) - 1;
                    int b = Integer.parseInt(fields[1]) - 1;
                    if (a < 0 || b < 0 || a >= rates.getDimension() || b >= rates.getDimension()) {
                        throw new RuntimeException(getOperatorName() + ": pair " + (a + 1) + " " + (b + 1) +
                                " in " + file + " is outside 1.." + rates.getDimension());
                    }
                    list.add(a);
                    list.add(b);
                }
            }
        } catch (IOException e) {
            throw new RuntimeException(getOperatorName() + ": cannot read " + file + ": " + e.getMessage());
        }
        int[] pairs = new int[list.size()];
        for (int i = 0; i < pairs.length; ++i) {
            pairs[i] = list.get(i);
        }
        return pairs;
    }

    @Override
    protected String getBaseOperatorName() {
        return OPERATOR_NAME + "(" + rates.getParameterName() + ")";
    }
}
