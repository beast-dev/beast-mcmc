/*
 * MultiTypeBirthDeathSerialSamplingModel.java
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
import dr.evolution.util.Taxon;
import dr.evomodel.tree.TreeChangedEvent;
import dr.evolution.util.Units;
import dr.inference.distribution.GeneralizedLinearModel;
import dr.inference.model.CompoundLikelihood;
import dr.inference.model.DesignMatrix;
import dr.inference.model.Likelihood;
import dr.inference.model.Model;
import dr.inference.model.ModelListener;
import dr.inference.model.Parameter;
import dr.inference.model.Variable;
import dr.util.Author;
import dr.util.Citable;
import dr.util.Citation;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.logging.Logger;
import java.util.regex.Pattern;

/**
 * @author Yucai Shao
 * @author Marc A. Suchard
 */
public class MultiTypeBirthDeathSerialSamplingModel extends SpeciationModel implements Citable {

    private static final String ELEMENT = "<multiTypeBirthDeathSerialSampling>";

    enum RootKind { ROOT, ORIGIN, PROFILE, CLUSTER }

    private final Parameter birthRate;
    private final Parameter deathRate;
    private final Parameter samplingRate;
    private final Parameter birthRateAmongTypes;
    private final Parameter r0;
    private final Parameter d;
    private final Parameter s;
    private final Parameter r0AmongTypes;
    private final GeneralizedLinearModel r0AmongTypesGlm;
    private final Parameter migrationRate;
    private final GeneralizedLinearModel migrationGlm;
    private final boolean epidemiological;
    private final boolean cladogenetic;
    private final Parameter treatmentProbability;
    private final Parameter samplingProbability;
    private final Parameter changeTimes;
    private final Parameter rootFrequencies;

    private int clusterSizeThreshold;

    static final String INTRODUCTION_PROFILE = "introductionProfile";
    private static final String TYPE_FREQUENCIES = "typeFrequencies";
    private static final String WINDOW_START = "windowStart";

    private final Parameter typeFrequencies;
    private final double windowStart;
    private final double windowEnd;

    private final int typeCount;
    private final int epochCount;
    private static final int MIN_GRID_CELLS = 100;
    private static final int MAX_GRID_CELLS = 100000;

    static final double AGE_PADDING = 1.02;
    static final double EXTINCTION_GRID_RATE_TIME = 0.07;
    private static final double[] QUARTER_POWERS = {1.0, 0x1.306fe0a31b715p0, 0x1.6a09e667f3bcdp0, 0x1.ae89f995ad3adp0};

    private final int gridSize;

    private final double fixedMaxAge;

    private boolean budgetWarned;

    private final IdentityHashMap<Tree, Integer> treeIndex = new IdentityHashMap<Tree, Integer>();

    private volatile Tree[] trees = new Tree[0];

    private volatile MultiTypeBirthDeathLikelihood[] cores = new MultiTypeBirthDeathLikelihood[0];

    private SpeciationLikelihood[] registered = new SpeciationLikelihood[0];

    private int[][] tipCodes = new int[0][];

    private double finalSampleOffset = 0.0;

    private void setFinalSampleOffset(double offset) {
        if (!(offset >= 0.0) || Double.isInfinite(offset)) {
            throw new IllegalArgumentException("finalSampleOffset must be at or above 0, not " + offset);
        }
        finalSampleOffset = offset;
        dropRates();
    }

    private Parameter originParameter;

    private boolean conditionOnSurvival = false;

    private void setOriginParameter(Parameter parameter) {
        if (parameter == null) throw new IllegalArgumentException("no origin parameter given");
        if (parameter.getDimension() != 1) {
            throw new IllegalArgumentException("<origin> has dimension " + parameter.getDimension() + "; it needs 1");
        }
        if (originParameter != null) throw new IllegalArgumentException("the model already has an <origin> parameter");
        if (hasClusterRequirements()) throw new IllegalArgumentException(ORIGIN_WITH_CLUSTER_FORM);
        double value = parameter.getParameterValue(0);
        if (!(value > 0.0) || Double.isInfinite(value)) {
            throw new IllegalArgumentException("the <origin> parameter must start positive and finite, not " + value);
        }
        originParameter = parameter;
        addVariable(parameter);
        dropRates();
    }

    public Parameter getOriginParameter() { return originParameter; }

    public boolean hasOrigin() { return originParameter != null; }

    double originValue() { return originParameter != null ? originParameter.getParameterValue(0) : 0.0; }

    private void setConditionOnSurvival(boolean condition) {
        if (!hasOrigin()) throw new IllegalArgumentException(CONDITION_WITHOUT_ORIGIN);
        conditionOnSurvival = condition;
    }

    public static final String CONDITION_WITHOUT_ORIGIN = "conditionOnSurvival needs an <origin>: without one the tree "
            + "is conditioned on its root";

    double originAge() { return hasOrigin() ? originValue() + finalSampleOffset : 0.0; }

    double rootAge(Tree tree) { return tree.getNodeHeight(tree.getRoot()) + finalSampleOffset; }

    MultiTypeBirthDeathLikelihood getCore(Tree tree) {
        int k = indexOf(tree);
        return cores[k];
    }

    @Override
    public void addModelListener(ModelListener listener) {
        if (listener instanceof SpeciationLikelihood
                && ((SpeciationLikelihood) listener).getSpeciationModel() == this) {
            SpeciationLikelihood likelihood = (SpeciationLikelihood) listener;
            Tree tree = likelihood.getTree();
            int k = indexOf(tree);
            synchronized (treeIndex) {
                if (registered[k] != null && registered[k] != likelihood) {
                    throw new IllegalArgumentException("tree " + tree.getId() + " already has a likelihood of model "
                            + describe() + "; a model evaluates each tree once");
                }
                registered[k] = likelihood;
            }
            tipCodes(k);
            if (!covers(tree)) warnNotCovered(tree);
            MultiTypeBirthDeathFlowTable built = builtTable();
            if (fixedMaxAge <= 0.0 && built != null && automaticMaxAge() > built.getMaxAge()) {
                invalidateGradients();
                dropRates();
                fireModelChanged();
            }
        }
        super.addModelListener(listener);
    }

    private void warnNotCovered(Tree tree) {
        double root = rootAge(tree);
        double origin = originValue();
        String bound;
        if (fixedMaxAge > 0.0 && !(root <= fixedMaxAge)) {
            bound = "beyond the fixed maxAge " + fixedMaxAge;
        } else if (!(origin > 0.0) || Double.isInfinite(origin)) {
            bound = "with an origin of value " + origin + ", which is not positive and finite";
        } else if (!(originAge() >= root)) {
            bound = "above the origin at age " + originAge();
        } else {
            bound = "below an origin at age " + originAge() + ", which lies beyond the fixed maxAge " + fixedMaxAge;
        }
        warn("tree " + (tree.getId() != null ? tree.getId() : "(no id)") + " has its root at age " + root + ", "
                + bound + ", so the starting state has log density -Infinity");
    }

    private void warn(String message) {
        Logger.getLogger("dr.evomodel").info("WARNING: " + ELEMENT + " " + describe() + ": " + message);
    }

    private int indexOf(Tree tree) {
        synchronized (treeIndex) {
            Integer known = treeIndex.get(tree);
            if (known != null) return known;
            if (hasClusterRequirements()) checkTipCount(tree);
            int k = trees.length;
            Tree[] grownTrees = Arrays.copyOf(trees, k + 1);
            grownTrees[k] = tree;
            MultiTypeBirthDeathLikelihood[] grownCores = Arrays.copyOf(cores, k + 1);
            grownCores[k] = newCore();
            registered = Arrays.copyOf(registered, k + 1);
            tipCodes = Arrays.copyOf(tipCodes, k + 1);
            treeIndex.put(tree, k);
            trees = grownTrees;
            cores = grownCores;
            if (tree instanceof Model) ((Model) tree).addModelListener(this);
            return k;
        }
    }

    private final boolean javaOnly = Boolean.getBoolean("java.only");
    private boolean beagleRefused;
    private static final AtomicBoolean JAVA_DEFAULT_LOGGED = new AtomicBoolean();

    private MultiTypeBirthDeathLikelihood newCore() {
        if (!javaOnly && !beagleRefused) {
            try {
                if (cores.length > 0 || BeagleMultiTypeBirthDeathLikelihood.resourceAsked()) {
                    MultiTypeBirthDeathLikelihood c = BeagleMultiTypeBirthDeathLikelihood.create(
                            typeCount, epochCount, cladogenetic, cores.length > 0 ? cores[0] : null);
                    if (c != null) return c;
                } else if (JAVA_DEFAULT_LOGGED.compareAndSet(false, true)) {
                    Logger.getLogger("dr.evomodel").info("  MTBD likelihood and gradients run in Java; -beagle_CPU, "
                            + "-beagle_GPU or -beagle_order runs them through BEAGLE");
                }
            } catch (LinkageError e) {
                Logger.getLogger("dr.evomodel").info("  MTBD likelihood and gradients through BEAGLE are not "
                        + "available (" + e.getMessage() + "), so using Java");
            }
            beagleRefused = true;
        }
        return new MultiTypeBirthDeathLikelihood(typeCount, epochCount, cladogenetic);
    }

    private MultiTypeBirthDeathSerialSamplingModel(String name,
                               Parameter typeFrequencies,
                               Double windowStart,
                               double windowEnd,
                               Parameter r0,
                               Parameter d,
                               Parameter s,
                               Parameter r0AmongTypes,
                               GeneralizedLinearModel r0AmongTypesGlm,
                               String[] types,
                               String typeAttribute,
                               Parameter birthRate,
                               Parameter deathRate,
                               Parameter samplingRate,
                               Parameter treatmentProbability,
                               Parameter samplingProbability,
                               Parameter migrationRate,
                               GeneralizedLinearModel migrationGlm,
                               Parameter birthRateAmongTypes,
                               Parameter changeTimes,
                               Parameter rootFrequencies,
                               int gridSize,
                               double fixedMaxAge,
                               Units.Type units) {
        super(name, units);

        this.types = types;
        this.typeAttribute = typeAttribute;
        for (int i = 0; i < types.length; i++) typeIndex.put(types[i], i);
        if (types.length == 1) {
            unknownTipCode = 0;
        } else if (types.length <= MultiTypeBirthDeathLikelihood.MAX_TIP_SET_TYPES) {
            unknownTipCode = MultiTypeBirthDeathLikelihood.tipSetCode((1 << types.length) - 1);
        } else {
            unknownTipCode = null;
        }
        this.birthRate = birthRate;
        this.deathRate = deathRate;
        this.samplingRate = samplingRate;
        this.birthRateAmongTypes = birthRateAmongTypes;
        this.r0 = r0;
        this.d = d;
        this.s = s;
        this.r0AmongTypesGlm = r0AmongTypesGlm;
        this.r0AmongTypes = r0AmongTypesGlm == null ? r0AmongTypes : null;
        this.migrationGlm = migrationGlm;
        this.migrationRate = migrationGlm == null ? migrationRate : null;
        this.epidemiological = r0 != null;
        this.cladogenetic = birthRateAmongTypes != null || this.r0AmongTypes != null || r0AmongTypesGlm != null;
        this.treatmentProbability = treatmentProbability;
        this.samplingProbability = samplingProbability;
        this.changeTimes = changeTimes;
        this.rootFrequencies = rootFrequencies;
        this.typeFrequencies = typeFrequencies;
        this.windowStart = windowStart != null ? windowStart : fixedMaxAge;
        this.windowEnd = windowEnd;

        this.typeCount = types.length;
        this.epochCount = changeTimes == null ? 1 : changeTimes.getDimension() + 1;
        this.gridSize = gridSize;
        this.fixedMaxAge = fixedMaxAge;

        for (Parameter p : new Parameter[]{this.birthRate, this.deathRate, this.samplingRate, this.r0, this.d, this.s,
                this.treatmentProbability, this.samplingProbability, this.migrationRate, this.birthRateAmongTypes,
                this.r0AmongTypes, this.changeTimes, this.rootFrequencies, this.typeFrequencies}) {
            if (p != null) addVariable(p);
        }
        if (migrationGlm != null) addModel(migrationGlm);
        if (r0AmongTypesGlm != null) addModel(r0AmongTypesGlm);
    }

    public MultiTypeBirthDeathSerialSamplingModel(String name, String[] types, String typeAttribute,
                                                  Parameter birthRate, Parameter deathRate, Parameter samplingRate,
                                                  Parameter birthRateAmongTypes, Parameter migrationRate,
                                                  Parameter treatmentProbability, Parameter samplingProbability,
                                                  Parameter rootFrequencies, Parameter typeFrequencies,
                                                  Double windowStart, double windowEnd,
                                                  Parameter origin, boolean conditionOnSurvival,
                                                  double[] epochStarts, double finalSampleOffset, double maxAge,
                                                  int extinctionGridSize, int clusterSizeThreshold, Units.Type units) {
        this(name, checkProfile(typeFrequencies, windowStart, windowEnd), windowStart, windowEnd,
                null, null, null, null, null, checkedTypes(types), typeAttribute,
                perType(birthRate, epochStarts, types.length, "birthRate"),
                perType(deathRate, epochStarts, types.length, "deathRate"),
                perType(samplingRate, epochStarts, types.length, "samplingRate"),
                treatment(treatmentProbability, epochStarts, types.length),
                presentSampling(samplingProbability, epochStarts, types.length),
                migration(migrationRate, epochStarts, types.length), null,
                birthRateAmongTypes == null ? null
                        : perPair(birthRateAmongTypes, epochStarts, types.length, "birthRateAmongTypes"),
                changeTimes(epochStarts),
                rootPrior(rootFrequencies, typeFrequencies, types.length),
                extinctionGridSize, maxAge, units);
        finish(origin, conditionOnSurvival, finalSampleOffset, clusterSizeThreshold);
    }

    public MultiTypeBirthDeathSerialSamplingModel(String name, String[] types, String typeAttribute,
                                                  Parameter r0, Parameter d, Parameter s, Parameter r0AmongTypes,
                                                  GeneralizedLinearModel r0AmongTypesGlm, Parameter migrationRate,
                                                  GeneralizedLinearModel migrationGlm,
                                                  Parameter treatmentProbability, Parameter samplingProbability,
                                                  Parameter rootFrequencies, Parameter typeFrequencies,
                                                  Double windowStart, double windowEnd,
                                                  Parameter origin, boolean conditionOnSurvival,
                                                  double[] epochStarts, double finalSampleOffset, double maxAge,
                                                  int extinctionGridSize, int clusterSizeThreshold, Units.Type units) {
        this(name, checkProfile(typeFrequencies, windowStart, windowEnd), windowStart, windowEnd,
                checkEpidemiologicalRates(r0, d, s, r0AmongTypes, r0AmongTypesGlm, migrationRate, migrationGlm,
                        types.length, epochs(epochStarts)),
                d, s, r0AmongTypes, r0AmongTypesGlm, checkedTypes(types), typeAttribute,
                null, null, null,
                treatment(treatmentProbability, epochStarts, types.length),
                presentSampling(samplingProbability, epochStarts, types.length),
                migrationRate, migrationGlm, null,
                changeTimes(epochStarts),
                rootPrior(rootFrequencies, typeFrequencies, types.length),
                extinctionGridSize, maxAge, units);
        finish(origin, conditionOnSurvival, finalSampleOffset, clusterSizeThreshold);
    }

    private static Parameter checkProfile(Parameter typeFrequencies, Double windowStart, double windowEnd) {
        if (typeFrequencies == null) {
            if (windowStart != null || windowEnd != 0.0) {
                throw new IllegalArgumentException("an introduction profile needs typeFrequencies");
            }
            return null;
        }
        if (!(windowEnd >= 0.0) || Double.isInfinite(windowEnd)) {
            throw new IllegalArgumentException("<" + INTRODUCTION_PROFILE + "> windowEnd must be at or above 0, not "
                    + windowEnd);
        }
        checkNonNegative(typeFrequencies, TYPE_FREQUENCIES);
        if (windowStart != null) {
            double start = windowStart;
            if (!(start > windowEnd)) throw new IllegalArgumentException(windowOrder(windowEnd, start));
        }
        return typeFrequencies;
    }

    private static void checkNonNegative(Parameter p, String label) {
        for (int i = 0; i < p.getDimension(); i++) {
            double v = p.getParameterValue(i);
            if (!(v >= 0.0) || Double.isInfinite(v)) {
                throw new IllegalArgumentException("<" + INTRODUCTION_PROFILE + "> every entry of " + label
                        + " must be finite and non-negative; entry " + (i + 1) + " is " + v);
            }
        }
    }

    private static int epochs(double[] epochStarts) { return epochStarts == null ? 1 : epochStarts.length; }

    private static Parameter checkEpidemiologicalRates(Parameter r0, Parameter d, Parameter s, Parameter r0AmongTypes,
                                                       GeneralizedLinearModel r0AmongTypesGlm, Parameter migrationRate,
                                                       GeneralizedLinearModel migrationGlm, int k, int e) {
        if (k == 1 && (migrationRate != null || migrationGlm != null)) {
            throw new IllegalArgumentException(needsTwoTypes("migrationRate"));
        }
        if (k == 1 && (r0AmongTypes != null || r0AmongTypesGlm != null)) {
            throw new IllegalArgumentException(needsTwoTypes("R0AmongTypes"));
        }
        checkShape(r0, e * k, k, "R0", false);
        checkShape(d, e * k, k, "D", false);
        checkShape(s, e * k, k, "S", false);
        int pairs = k * (k - 1);
        if (migrationGlm != null) {
            checkFixedEffectsOnly(migrationGlm, "migrationRate");
        } else if (migrationRate != null) {
            checkShape(migrationRate, e * pairs, pairs, "migrationRate", true);
        }
        if (r0AmongTypesGlm != null) {
            checkFixedEffectsOnly(r0AmongTypesGlm, "R0AmongTypes");
        } else if (r0AmongTypes != null) {
            checkShape(r0AmongTypes, e * pairs, pairs, "R0AmongTypes", true);
        }
        return r0;
    }

    private static void checkFixedEffectsOnly(GeneralizedLinearModel glm, String child) {
        if (glm.getNumberOfRandomEffects() != 0) {
            throw new IllegalArgumentException("<" + child + ">: the <glmModel> has random effects, which are not "
                    + "supported");
        }
    }

    private static Parameter checkShape(Parameter p, int size, int block, String child, boolean pair) {
        int d = p.getDimension();
        if (d == size || d == 1 || d == block) return p;
        throw new IllegalArgumentException(shapes(child, d, block, size, pair));
    }

    private static String shapes(String child, int d, int block, int size, boolean pair) {
        String one = pair ? "one per ordered pair" : "one per type";
        String text = "<" + child + "> has dimension " + d + "; it needs 1";
        if (size == 1) return text;
        text += " (all " + (pair ? "pairs" : "types") + ")";
        if (block == 1) return text + " or " + size + " (" + one + " and epoch)";
        if (size == block) return text + " or " + block + " (" + one + ")";
        return text + ", " + block + " (" + one + ") or " + size + " (" + one + " and epoch)";
    }

    private static Parameter perType(Parameter p, double[] starts, int k, String label) {
        return checkShape(p, epochs(starts) * k, k, label, false);
    }

    private static Parameter perPair(Parameter p, double[] starts, int k, String label) {
        if (k == 1) throw new IllegalArgumentException(needsTwoTypes(label));
        return checkShape(p, epochs(starts) * k * (k - 1), k * (k - 1), label, true);
    }

    private static String needsTwoTypes(String child) {
        return "<" + child + "> needs at least two types; types lists one";
    }

    private static Parameter treatment(Parameter p, double[] starts, int k) {
        if (p == null) return new Parameter.Default(epochs(starts) * k, 1.0);
        return perType(p, starts, k, "treatmentProbability");
    }

    private static Parameter presentSampling(Parameter p, double[] starts, int k) {
        if (p == null) return new Parameter.Default(k, 0.0);
        int d = p.getDimension();
        if (d != 1 && d != k && d == epochs(starts) * k) {
            throw new IllegalArgumentException(shapes("samplingProbability", d, k, k, false)
                    + ": it is a sampling pulse at the present, and pulses in past epochs are not supported");
        }
        return checkShape(p, k, k, "samplingProbability", false);
    }

    private static Parameter migration(Parameter p, double[] starts, int k) {
        if (p == null) return null;
        return perPair(p, starts, k, "migrationRate");
    }

    private static Parameter changeTimes(double[] starts) {
        if (starts == null) return null;
        if (starts[0] != 0.0) {
            throw new IllegalArgumentException("grids must start at 0 (the present), not " + starts[0]);
        }
        for (int k = 1; k < starts.length; k++) {
            if (!(starts[k] > starts[k - 1]) || Double.isInfinite(starts[k])) {
                throw new IllegalArgumentException("grids must increase strictly: value " + (k + 1) + " (" + starts[k]
                        + ") is not above value " + k + " (" + starts[k - 1] + ")");
            }
        }
        return starts.length == 1 ? null : new Parameter.Default(Arrays.copyOfRange(starts, 1, starts.length));
    }

    private static Parameter rootPrior(Parameter rootFrequencies, Parameter typeFrequencies, int k) {
        if (rootFrequencies != null && typeFrequencies != null) {
            throw new IllegalArgumentException("give rootFrequencies or an introduction profile, not both");
        }
        if (rootFrequencies != null && rootFrequencies.getDimension() != k) {
            throw new IllegalArgumentException("<rootFrequencies> has dimension " + rootFrequencies.getDimension()
                    + "; it needs " + k + " (one per type)");
        }
        return rootFrequencies != null || typeFrequencies != null ? rootFrequencies : new Parameter.Default(k, 1.0 / k);
    }

    private void finish(Parameter origin, boolean condition, double offset, int k) {
        setFinalSampleOffset(offset);
        if (k > 0) setClusterSizeThreshold(k);
        if (origin != null) {
            setOriginParameter(origin);
            setConditionOnSurvival(condition);
        } else if (condition) {
            throw new IllegalArgumentException(CONDITION_WITHOUT_ORIGIN);
        }
        if (hasIntroductionProfile()) checkIntroductionProfile();
    }

    private void checkIntroductionProfile() {
        if (hasOrigin()) throw new IllegalArgumentException(ORIGIN_WITH_PROFILE);
        if (!(fixedMaxAge > 0.0)) {
            throw new IllegalArgumentException("<" + INTRODUCTION_PROFILE + "> needs the maxAge attribute");
        }
        String who = "<" + INTRODUCTION_PROFILE + "> " + getModelName() + "." + INTRODUCTION_PROFILE;
        int tf = typeFrequencies.getDimension();
        if (tf != typeCount && tf != epochCount * typeCount) {
            throw new IllegalArgumentException(who + ": " + TYPE_FREQUENCIES + " has dimension " + tf + "; it needs "
                    + typeCount + " (one mix for every epoch) or " + epochCount * typeCount + " (" + epochCount
                    + " epochs x " + typeCount + " types)");
        }
        int rows = tf / typeCount;
        for (int r = 0; r < rows; r++) {
            double sum = 0.0;
            for (int i = 0; i < typeCount; i++) sum += typeFrequencies.getParameterValue(r * typeCount + i);
            if (!(sum > 0.0)) {
                throw new IllegalArgumentException(who + ": row " + (r + 1) + " of " + TYPE_FREQUENCIES + " sums to 0");
            }
        }
        if (!(windowStart <= fixedMaxAge)) {
            throw new IllegalArgumentException("<" + INTRODUCTION_PROFILE + "> " + WINDOW_START + " (" + windowStart
                    + ") must lie at or below maxAge (" + fixedMaxAge + ")");
        }
        if (!(windowEnd < windowStart)) throw new IllegalArgumentException(windowOrder(windowEnd, windowStart));
    }

    private static String windowOrder(double windowEnd, double windowStart) {
        return "<" + INTRODUCTION_PROFILE + "> windowEnd (" + windowEnd + ") must lie below " + WINDOW_START + " ("
                + windowStart + ")";
    }

    static final String ORIGIN_WITH_PROFILE = "<introductionProfile> cannot be combined with <origin>: a model with an "
            + "origin takes <rootFrequencies>";

    public boolean hasIntroductionProfile() { return typeFrequencies != null; }

    public Parameter getBirthRateParameter() { return birthRate; }

    public Parameter getDeathRateParameter() { return deathRate; }

    public Parameter getSamplingRateParameter() { return samplingRate; }

    public Parameter getBirthRateAmongTypesParameter() { return birthRateAmongTypes; }

    public Parameter getMigrationRateParameter() { return migrationRate; }

    public GeneralizedLinearModel getMigrationGlm() { return migrationGlm; }

    public Parameter getR0Parameter() { return r0; }

    public Parameter getDParameter() { return d; }

    public Parameter getSParameter() { return s; }

    public Parameter getR0AmongTypesParameter() { return r0AmongTypes; }

    public GeneralizedLinearModel getR0AmongTypesGlm() { return r0AmongTypesGlm; }

    public boolean isEpidemiological() { return epidemiological; }

    static final String CLUSTER_FORM = "the cluster form (clusterSizeThreshold of 3 or more)";

    static final String ORIGIN_WITH_CLUSTER_FORM = "clusterSizeThreshold cannot be combined with <origin>: the cluster "
            + "form conditions on the cluster's root";

    public static final String THRESHOLD_BELOW_TWO = "clusterSizeThreshold must be at least 2, not ";

    private void setClusterSizeThreshold(int k) {
        if (k < 2) throw new IllegalArgumentException(THRESHOLD_BELOW_TWO + k);
        if (hasOrigin()) throw new IllegalArgumentException(ORIGIN_WITH_CLUSTER_FORM);
        clusterSizeThreshold = k;
        clusterFormValuesValid(true);
        dropRates();
    }

    public boolean isClusterForm() { return clusterSizeThreshold >= 3; }

    public boolean fixedRootFrequenciesExact() {
        if (typeCount == 1 || rootFrequencies == null) return true;
        int only = -1;
        for (int i = 0; i < typeCount; i++) {
            double f = rootFrequencies.getParameterValue(i);
            if (f == 0.0) continue;
            if (only >= 0) return false;
            only = i;
        }
        if (only < 0) return false;
        double[][][] migration = byPair(migrationRates());
        double[][][] cross = cladogenetic ? byPair(crossBirthRates()) : null;
        for (int e = 0; e < epochCount; e++) {
            for (int j = 0; j < typeCount; j++) {
                if (j == only) continue;
                if (migration[e][only][j] != 0.0) return false;
                if (cross != null && cross[e][only][j] != 0.0) return false;
            }
        }
        return true;
    }

    boolean hasClusterRequirements() { return clusterSizeThreshold > 0; }

    private boolean clusterFormValuesValid(boolean refuse) {
        for (int i = 0; i < treatmentProbability.getDimension(); i++) {
            double value = treatmentProbability.getParameterValue(i);
            if (value != 1.0) {
                if (!refuse) return false;
                throw new IllegalArgumentException("clusterSizeThreshold needs treatmentProbability 1; value " + (i + 1)
                        + " is " + value);
            }
        }
        for (int i = 0; i < samplingProbability.getDimension(); i++) {
            double value = samplingProbability.getParameterValue(i);
            if (value != 0.0) {
                if (!refuse) return false;
                throw new IllegalArgumentException("clusterSizeThreshold needs samplingProbability 0; value " + (i + 1)
                        + " is " + value);
            }
        }
        return true;
    }

    private void checkTipCount(Tree tree) {
        int tips = tree.getExternalNodeCount();
        if (tips < clusterSizeThreshold) {
            String id = tree.getId() != null ? tree.getId() : "of model " + describe();
            throw new IllegalArgumentException("cluster tree " + id + " has " + tips + " tips, below "
                    + "clusterSizeThreshold " + clusterSizeThreshold + ": it would not have been kept");
        }
    }

    boolean covers(Tree tree) {
        if (fixedMaxAge > 0.0 && !(rootAge(tree) <= fixedMaxAge)) return false;
        if (hasOrigin()) {
            double value = originValue();
            if (!(value > 0.0) || Double.isInfinite(value)) return false;
            double age = originAge();
            if (!(age >= rootAge(tree))) return false;
            if (fixedMaxAge > 0.0 && !(age <= fixedMaxAge)) return false;
        }
        return true;
    }

    @Override
    public double calculateTreeLogLikelihood(Tree tree) {
        int k = preparedSlot(tree, false);
        if (k < 0) return Double.NEGATIVE_INFINITY;
        double logL = cores[k].calculateLogLikelihood(tree, tipCodes(k));
        if (!(logL < Double.POSITIVE_INFINITY)) logL = Double.NEGATIVE_INFINITY;
        return logL;
    }

    MultiTypeBirthDeathLikelihood prepare(Tree tree, boolean priorOnly) {
        int k = preparedSlot(tree, priorOnly);
        return k < 0 ? null : cores[k];
    }

    private int preparedSlot(Tree tree, boolean priorOnly) {
        if (!covers(tree)) return -1;
        int k = indexOf(tree);
        if (hasClusterRequirements() && !clusterFormValuesValid(false)) return -1;
        MultiTypeBirthDeathFlowTable stateTable = syncCurrent(k);
        MultiTypeBirthDeathLikelihood core = cores[k];
        if (!setRootTerm(core, tree, stateTable)) return -1;
        if (priorOnly && core.needsSweep()) core.setRootConditioning(core.getRootPrior(), rootAge(tree));
        return k;
    }

    private boolean setRootTerm(MultiTypeBirthDeathLikelihood core, Tree tree,
                                MultiTypeBirthDeathFlowTable stateTable) {
        double age = rootAge(tree);
        Object[] stem = null;
        double[] read = null;
        double[] norm = {Double.NaN};
        if (hasIntroductionProfile()) {
            stem = stemWeight(stateTable);
            read = stateTable.readStemWeight(stem, age, norm);
            if (read == null) return false;
        }
        if (isClusterForm()) {
            return core.setClusterTerm(stateTable, read != null ? read : rootFrequencies.getParameterValues(), stem,
                    norm[0], age);
        }
        if (read != null) {
            core.setProfileTerm(stateTable, read, stem, norm[0], age);
        } else if (hasOrigin()) {
            core.setOriginTerm(rootFrequencies.getParameterValues(), age, originAge(), conditionOnSurvival);
        } else {
            core.setRootConditioning(rootFrequencies.getParameterValues(), age);
        }
        return true;
    }

    @Override
    public double calculateTreeLogLikelihood(Tree tree, Set<Taxon> exclude) {
        if (exclude != null && !exclude.isEmpty()) {
            throw new UnsupportedOperationException(
                    "excluding taxa is not supported by the multi-type birth-death model");
        }
        return calculateTreeLogLikelihood(tree);
    }

    double[][] forestGradients(List<Tree> trees) {
        checkListedOnce(trees);
        int count = trees.size();
        MultiTypeBirthDeathLikelihood[] forest = new MultiTypeBirthDeathLikelihood[count];
        Tree[] forestTrees = new Tree[count];
        int[][] forestTips = new int[count][];
        for (int i = 0; i < count; i++) {
            Tree tree = trees.get(i);
            int k = preparedSlot(tree, false);
            if (k < 0) throw new ArithmeticException("log likelihood is not finite");
            forest[i] = cores[k];
            forestTrees[i] = tree;
            forestTips[i] = tipCodes(k);
        }
        return forest[0].forestGradient(forest, forestTrees, forestTips);
    }

    private Object[] stemWeight(MultiTypeBirthDeathFlowTable stateTable) {
        return stateTable.stemWeight(profileMix(), introductionRates(), windowStart, windowEnd);
    }

    private double[] introductionRates() {
        double[] rate = new double[epochCount];
        for (int e = 0; e < epochCount; e++) rate[e] = 1.0;
        return rate;
    }

    private void keepStoredStemWeight(MultiTypeBirthDeathFlowTable stateTable, double[][] mix) {
        if (stateTable == null || mix == null) return;
        stateTable.keepStemWeight(mix, introductionRates(), windowStart, windowEnd);
    }

    private double[][] profileMix() {
        double[][] raw = new double[epochCount][typeCount];
        boolean perEpoch = typeFrequencies.getDimension() == epochCount * typeCount;
        for (int e = 0; e < epochCount; e++) {
            for (int i = 0; i < typeCount; i++) {
                raw[e][i] = typeFrequencies.getParameterValue((perEpoch ? e * typeCount : 0) + i);
            }
        }
        return raw;
    }

    public double getOriginGradient(Tree tree) {
        if (originParameter == null) {
            throw new IllegalStateException(ELEMENT + " " + describe() + " has no <origin> parameter");
        }
        double logL = calculateTreeLogLikelihood(tree);
        int k = preparedSlot(tree, false);
        if (Double.isNaN(logL) || Double.isInfinite(logL) || k < 0) {
            throw new ArithmeticException("log likelihood is not finite");
        }
        double derivative = cores[k].originDerivative();
        if (Double.isNaN(derivative) || Double.isInfinite(derivative)) {
            throw new ArithmeticException("the origin derivative is not finite");
        }
        return derivative;
    }

    public double[] getNodeAgeGradient(Tree tree) {
        if (isClusterForm()) {
            throw new UnsupportedOperationException(ELEMENT + " " + describe() + ": the node-age gradient is not "
                    + "available for " + CLUSTER_FORM + "; its root normaliser moves with the root age");
        }
        if (hasIntroductionProfile()) {
            throw new UnsupportedOperationException(ELEMENT + " " + describe() + ": the node-age gradient is not "
                    + "available with an <" + INTRODUCTION_PROFILE + ">; the stem-weight read moves with the root age");
        }
        int k = preparedSlot(tree, false);
        if (k < 0) throw new ArithmeticException("log likelihood is not finite");
        return cores[k].calculateNodeAgeGradient(tree, tipCodes(k));
    }

    public double[] getGradientLogDensity(Tree tree) {
        int k = preparedSlot(tree, false);
        if (k < 0) throw new ArithmeticException("log likelihood is not finite");
        return cores[k].calculateGradient(tree, tipCodes(k));
    }

    private final Object gradientLock = new Object();
    private Tree[] naturalTrees;
    private double[] natural;
    private Tree[] originTrees;
    private double originDerivative;
    private boolean originKnown;
    private Tree nodeTree;
    private double[] nodeAges;
    private Tree[] storedNaturalTrees;
    private double[] storedNatural;
    private Tree[] storedOriginTrees;
    private double storedOriginDerivative;
    private boolean storedOriginKnown;
    private Tree storedNodeTree;
    private double[] storedNodeAges;

    int naturalGradientPasses;

    double[] getNaturalGradient(List<Tree> trees) {
        synchronized (gradientLock) {
            if (natural == null || !sameTrees(naturalTrees, trees)) {
                double[] g;
                if (trees.size() == 1) {
                    g = getGradientLogDensity(trees.get(0));
                } else {
                    double[][] parts = forestGradients(trees);
                    g = parts[0].clone();
                    for (int t = 1; t < parts.length; t++) for (int k = 0; k < g.length; k++) g[k] += parts[t][k];
                }
                natural = g;
                naturalTrees = trees.toArray(new Tree[0]);
                naturalGradientPasses++;
            }
            return natural.clone();
        }
    }

    double getOriginGradient(List<Tree> trees) {
        synchronized (gradientLock) {
            if (!originKnown || !sameTrees(originTrees, trees)) {
                double d = getOriginGradient(trees.get(0));
                for (int t = 1; t < trees.size(); t++) d += getOriginGradient(trees.get(t));
                originDerivative = d;
                originTrees = trees.toArray(new Tree[0]);
                originKnown = true;
            }
            return originDerivative;
        }
    }

    double[] getNodeHeightGradient(Tree tree) {
        synchronized (gradientLock) {
            if (nodeAges == null || nodeTree != tree) {
                nodeAges = getNodeAgeGradient(tree);
                nodeTree = tree;
            }
            return nodeAges.clone();
        }
    }

    private static boolean sameTrees(Tree[] cached, List<Tree> trees) {
        if (cached == null || cached.length != trees.size()) return false;
        for (int t = 0; t < cached.length; t++) {
            if (cached[t] != trees.get(t)) return false;
        }
        return true;
    }

    private void invalidateGradients() {
        synchronized (gradientLock) {
            natural = null;
            originKnown = false;
            nodeAges = null;
        }
    }

    private static final String ONE_MODEL = "every likelihood given must be a <speciationLikelihood> whose model is "
            + "one and the same " + ELEMENT;

    static List<SpeciationLikelihood> speciationLikelihoods(List<Likelihood> children) {
        List<SpeciationLikelihood> out = new ArrayList<SpeciationLikelihood>();
        for (Likelihood child : children) expand(child, out);
        if (out.isEmpty()) throw new IllegalArgumentException(ONE_MODEL);
        SpeciationModel model = out.get(0).getSpeciationModel();
        for (SpeciationLikelihood likelihood : out) {
            if (!(model instanceof MultiTypeBirthDeathSerialSamplingModel)
                    || likelihood.getSpeciationModel() != model) {
                throw new IllegalArgumentException(ONE_MODEL);
            }
        }
        checkListedOnce(treesOf(out));
        return out;
    }

    static List<Tree> treesOf(List<SpeciationLikelihood> leaves) {
        List<Tree> trees = new ArrayList<Tree>(leaves.size());
        for (SpeciationLikelihood leaf : leaves) trees.add(leaf.getTree());
        return trees;
    }

    private static void expand(Likelihood likelihood, List<SpeciationLikelihood> out) {
        if (likelihood instanceof CompoundLikelihood) {
            for (Likelihood child : ((CompoundLikelihood) likelihood).getLikelihoods()) expand(child, out);
        } else if (likelihood instanceof SpeciationLikelihood) {
            out.add((SpeciationLikelihood) likelihood);
        } else {
            throw new IllegalArgumentException(ONE_MODEL);
        }
    }

    private static void checkListedOnce(List<Tree> trees) {
        Set<Tree> seen = Collections.newSetFromMap(new IdentityHashMap<Tree, Boolean>());
        for (Tree tree : trees) {
            if (!seen.add(tree)) {
                throw new IllegalArgumentException("tree " + (tree.getId() != null ? tree.getId() : "unnamed")
                        + " is listed twice; a model evaluates each tree once");
            }
        }
    }

    private String describe() {
        return getId() != null ? getId() : getModelName();
    }

    private final Object rateLock = new Object();
    private MultiTypeBirthDeathFlowTable table;
    private double[][] treatment;
    private long generation;
    private MultiTypeBirthDeathFlowTable storedTable;
    private double[][] storedTreatment;
    private long storedGeneration;
    private double[][] storedProfileMix;
    private long generations;

    private void ensureRates(double automatic) {
        double maxAge = fixedMaxAge > 0.0 ? fixedMaxAge : automatic;
        if (table != null && table.getMaxAge() == maxAge) return;
        MultiTypeBirthDeathFlowTable candidate = tableFromParameters(maxAge);
        double[][] fresh = treatmentFromParameters();
        if (!budgetWarned) {
            String refusal = candidate.budgetRefusal();
            if (refusal != null) {
                budgetWarned = true;
                warn(refusal + ". Such states have log density -Infinity; this warning is not repeated.");
            }
        }
        table = MultiTypeBirthDeathFlowTable.shared(candidate);
        treatment = fresh;
        generation = ++generations;
        if (storedTable != table) keepStoredStemWeight(storedTable, storedProfileMix);
    }

    private void dropRates() {
        synchronized (rateLock) {
            table = null;
        }
    }

    private MultiTypeBirthDeathFlowTable builtTable() {
        synchronized (rateLock) {
            return table;
        }
    }

    private double automaticMaxAge() {
        double oldest = originAge();
        for (Tree tree : trees) oldest = Math.max(oldest, rootAge(tree));
        return ladder(AGE_PADDING * oldest);
    }

    private void syncCore(int k, MultiTypeBirthDeathFlowTable stateTable, double[][] stateTreatment,
                          long stateGeneration) {
        MultiTypeBirthDeathLikelihood core = cores[k];
        if (core.getRateGeneration() == stateGeneration) return;
        core.setRates(stateTable, stateTreatment, finalSampleOffset, trees[k].getNodeCount());
        core.setRateGeneration(stateGeneration);
    }

    private MultiTypeBirthDeathFlowTable syncCurrent(int k) {
        double automatic = fixedMaxAge > 0.0 ? 0.0 : automaticMaxAge();
        MultiTypeBirthDeathFlowTable stateTable;
        double[][] stateTreatment;
        long stateGeneration;
        synchronized (rateLock) {
            ensureRates(automatic);
            stateTable = table;
            stateTreatment = treatment;
            stateGeneration = generation;
        }
        syncCore(k, stateTable, stateTreatment, stateGeneration);
        return stateTable;
    }

    static double ladder(double x) {
        if (!(x > 0.0) || Double.isInfinite(x)) {
            throw new IllegalArgumentException("the automatic maxAge needs a positive finite age, not " + x);
        }
        int k = (int) Math.ceil(4.0 * Math.log(x) / Math.log(2.0));
        while (rung(k) < x) k++;
        while (rung(k - 1) >= x) k--;
        return rung(k);
    }

    private static double rung(int k) {
        return Math.scalb(QUARTER_POWERS[k & 3], k >> 2);
    }

    private int[] gridCells(double maxTotalRate, double[] changes, double maxAge) {
        int total;
        if (gridSize > 0) {
            total = gridSize;
        } else {
            double cells = Math.ceil(maxAge * maxTotalRate / EXTINCTION_GRID_RATE_TIME);
            total = (int) Math.max(MIN_GRID_CELLS, Math.min(MAX_GRID_CELLS, cells));
        }
        if (referenceFractions == null) {
            referenceFractions = MultiTypeBirthDeathFlowTable.pieceFractions(changes, maxAge);
        }
        return MultiTypeBirthDeathFlowTable.cellsForState(total, referenceFractions,
                MultiTypeBirthDeathFlowTable.pieceFractions(changes, maxAge));
    }

    private double[] referenceFractions;

    private MultiTypeBirthDeathFlowTable tableFromParameters(double maxAge) {
        double[][] birth = new double[epochCount][typeCount];
        double[][] death = new double[epochCount][typeCount];
        double[][] sampling = new double[epochCount][typeCount];
        for (int e = 0; e < epochCount; e++) {
            for (int i = 0; i < typeCount; i++) {
                int q = e * typeCount + i;
                if (epidemiological) {
                    birth[e][i] = entry(r0, q) * entry(d, q);
                    death[e][i] = entry(d, q) * (1.0 - entry(s, q));
                    sampling[e][i] = entry(d, q) * entry(s, q);
                } else {
                    birth[e][i] = entry(birthRate, q);
                    death[e][i] = entry(deathRate, q);
                    sampling[e][i] = entry(samplingRate, q);
                }
            }
        }
        double[] rho = new double[typeCount];
        for (int i = 0; i < typeCount; i++) rho[i] = entry(samplingProbability, i);
        double[][][] cross = cladogenetic ? byPair(crossBirthRates()) : null;
        double[][][] migration = byPair(migrationRates());
        double[] changes = changeTimes == null ? null : changeTimes.getParameterValues();
        int[] cells = gridCells(MultiTypeBirthDeathFlowTable.maxTotalRate(birth, cross, death, sampling, migration),
                changes == null ? new double[0] : changes, maxAge);
        return new MultiTypeBirthDeathFlowTable(birth, cross, death, sampling, rho, migration, changes, maxAge, cells,
                isClusterForm() ? clusterSizeThreshold : 0, MultiTypeBirthDeathFlowTable.DEFAULT_CELL_RATE_TIME,
                MultiTypeBirthDeathFlowTable.DEFAULT_BLOCK_RATE_TIME, MultiTypeBirthDeathFlowTable.DEFAULT_ORDER,
                MultiTypeBirthDeathFlowTable.DEFAULT_MAGNUS_ORDER);
    }

    private double[][] treatmentFromParameters() {
        double[][] removal = new double[epochCount][typeCount];
        for (int e = 0; e < epochCount; e++) {
            for (int i = 0; i < typeCount; i++) removal[e][i] = entry(treatmentProbability, e * typeCount + i);
        }
        return removal;
    }

    private static double entry(Parameter p, int q) {
        return p.getParameterValue(q % p.getDimension());
    }

    private int pairRateCount() { return epochCount * typeCount * (typeCount - 1); }

    private double[] pairRates(GeneralizedLinearModel glm, Parameter p, String label) {
        if (glm != null) return glmRates(glm, label);
        double[] rates = new double[pairRateCount()];
        if (p != null) {
            for (int k = 0; k < rates.length; k++) rates[k] = entry(p, k);
        }
        return rates;
    }

    private double[] migrationRates() {
        return pairRates(migrationGlm, migrationRate, "migrationRate");
    }

    private double[] crossBirthRates() {
        if (!epidemiological) return pairRates(null, birthRateAmongTypes, "birthRateAmongTypes");
        int pairs = typeCount * (typeCount - 1);
        double[] rates = new double[pairRateCount()];
        double[] reproductive = reproductiveNumbersAmongTypes();
        for (int k = 0; k < rates.length; k++) {
            int e = k / pairs, i = (k % pairs) / (typeCount - 1);
            rates[k] = reproductive[k] * entry(d, e * typeCount + i);
        }
        return rates;
    }

    private double[] reproductiveNumbersAmongTypes() {
        return pairRates(r0AmongTypesGlm, r0AmongTypes, "R0AmongTypes");
    }

    private double[] glmRates(GeneralizedLinearModel glm, String label) {
        int count = pairRateCount();
        double[] xBeta = glm.getXBeta();
        if (xBeta.length != count) {
            throw new IllegalStateException("the " + label + " GLM has " + xBeta.length
                    + " rows but the model has " + count + " rates");
        }
        double[] rates = new double[count];
        for (int i = 0; i < count; i++) rates[i] = Math.exp(xBeta[i]);
        return rates;
    }

    private double[][][] byPair(double[] values) {
        double[][][] out = new double[epochCount][typeCount][typeCount];
        int perEpoch = typeCount * (typeCount - 1);
        for (int e = 0; e < epochCount; e++) {
            int at = 0;
            for (int i = 0; i < typeCount; i++) {
                for (int j = 0; j < typeCount; j++) {
                    if (i == j) continue;
                    out[e][i][j] = values[e * perEpoch + at];
                    at++;
                }
            }
        }
        return out;
    }

    static int ratesPerEpoch(int typeCount, boolean cladogenetic) {
        return 3 * typeCount + typeCount * (typeCount - 1) + (cladogenetic ? typeCount * (typeCount - 1) : 0);
    }

    static int gradientDimension(int typeCount, int epochCount, boolean cladogenetic) {
        return epochCount * ratesPerEpoch(typeCount, cladogenetic);
    }

    static int birthIndex(int typeCount, boolean cladogenetic, int epoch, int type) {
        return epoch * ratesPerEpoch(typeCount, cladogenetic) + type;
    }

    static int deathIndex(int typeCount, boolean cladogenetic, int epoch, int type) {
        return epoch * ratesPerEpoch(typeCount, cladogenetic) + typeCount + type;
    }

    static int samplingIndex(int typeCount, boolean cladogenetic, int epoch, int type) {
        return epoch * ratesPerEpoch(typeCount, cladogenetic) + 2 * typeCount + type;
    }

    static int migrationIndex(int typeCount, boolean cladogenetic, int epoch, int from, int to) {
        if (from == to || from < 0 || to < 0 || from >= typeCount || to >= typeCount) {
            throw new IllegalArgumentException("no such migration rate");
        }
        int offset = from * (typeCount - 1) + (to > from ? to - 1 : to);
        return epoch * ratesPerEpoch(typeCount, cladogenetic) + 3 * typeCount + offset;
    }

    static int crossIndex(int typeCount, boolean cladogenetic, int epoch, int from, int to) {
        if (!cladogenetic) {
            throw new IllegalStateException("the model has no cross-birth rates");
        }
        if (from == to || from < 0 || to < 0 || from >= typeCount || to >= typeCount) {
            throw new IllegalArgumentException("no such cross-birth rate");
        }
        int offset = from * (typeCount - 1) + (to > from ? to - 1 : to);
        return epoch * ratesPerEpoch(typeCount, cladogenetic) + 3 * typeCount + typeCount * (typeCount - 1) + offset;
    }

    private int typeSlot(int dim, int e, int i) {
        return dim == 1 ? 0 : dim == typeCount ? i : e * typeCount + i;
    }

    double[] pullBackR0(double[] natural) {
        double[] out = new double[r0.getDimension()];
        for (int e = 0; e < epochCount; e++) {
            for (int i = 0; i < typeCount; i++) {
                int q = e * typeCount + i;
                double gBirth = natural[birthIndex(typeCount, cladogenetic, e, i)];
                double dq = entry(d, q);
                out[typeSlot(out.length, e, i)] += gBirth * dq;
            }
        }
        return out;
    }

    double[] pullBackD(double[] natural) {
        double[] out = new double[d.getDimension()];
        for (int e = 0; e < epochCount; e++) {
            for (int i = 0; i < typeCount; i++) {
                int q = e * typeCount + i;
                double gBirth = natural[birthIndex(typeCount, cladogenetic, e, i)];
                double gDeath = natural[deathIndex(typeCount, cladogenetic, e, i)];
                double gSampling = natural[samplingIndex(typeCount, cladogenetic, e, i)];
                double rq = entry(r0, q), sq = entry(s, q);
                out[typeSlot(out.length, e, i)] += gBirth * rq + gDeath * (1.0 - sq) + gSampling * sq;
            }
        }
        if (!cladogenetic) return out;
        double[] reproductive = reproductiveNumbersAmongTypes();
        int k = 0;
        for (int e = 0; e < epochCount; e++) {
            for (int i = 0; i < typeCount; i++) {
                int slot = typeSlot(out.length, e, i);
                for (int j = 0; j < typeCount; j++) {
                    if (i == j) continue;
                    double g = natural[crossIndex(typeCount, cladogenetic, e, i, j)];
                    double rij = reproductive[k];
                    out[slot] += g * rij;
                    k++;
                }
            }
        }
        return out;
    }

    double[] pullBackS(double[] natural) {
        double[] out = new double[s.getDimension()];
        for (int e = 0; e < epochCount; e++) {
            for (int i = 0; i < typeCount; i++) {
                int q = e * typeCount + i;
                double gDeath = natural[deathIndex(typeCount, cladogenetic, e, i)];
                double gSampling = natural[samplingIndex(typeCount, cladogenetic, e, i)];
                double dq = entry(d, q);
                out[typeSlot(out.length, e, i)] += dq * (gSampling - gDeath);
            }
        }
        return out;
    }

    double[] pullBackMigration(double[] natural) {
        double[] glm = migrationGlm != null ? glmRates(migrationGlm, "migrationRate") : null;
        double[] weighted = new double[pairRateCount()];
        int k = 0;
        for (int e = 0; e < epochCount; e++) {
            for (int i = 0; i < typeCount; i++) {
                for (int j = 0; j < typeCount; j++) {
                    if (i == j) continue;
                    double g = natural[migrationIndex(typeCount, cladogenetic, e, i, j)];
                    weighted[k] = glm != null ? g * glm[k] : g;
                    k++;
                }
            }
        }
        if (migrationGlm != null) return glmGradient(migrationGlm, weighted);
        return pairs(weighted, migrationRate.getDimension());
    }

    double[] pullBackR0AmongTypes(double[] natural) {
        double[] reproductive = reproductiveNumbersAmongTypes();
        double[] crossWeighted = new double[pairRateCount()];
        int k = 0;
        for (int e = 0; e < epochCount; e++) {
            for (int i = 0; i < typeCount; i++) {
                int q = e * typeCount + i;
                double dq = entry(d, q);
                for (int j = 0; j < typeCount; j++) {
                    if (i == j) continue;
                    double g = natural[crossIndex(typeCount, cladogenetic, e, i, j)];
                    double rij = reproductive[k];
                    double dR = g * dq;
                    crossWeighted[k] = r0AmongTypesGlm != null ? dR * rij : dR;
                    k++;
                }
            }
        }
        if (r0AmongTypesGlm != null) return glmGradient(r0AmongTypesGlm, crossWeighted);
        return pairs(crossWeighted, r0AmongTypes.getDimension());
    }

    private static double[] pairs(double[] weighted, int dim) {
        double[] out = new double[dim];
        if (dim == 1) {
            double sum = 0.0;
            for (double w : weighted) sum += w;
            out[0] += sum;
        } else {
            for (int k = 0; k < weighted.length; k++) out[k % dim] += weighted[k];
        }
        return out;
    }

    private static double[] glmGradient(GeneralizedLinearModel glm, double[] weighted) {
        int count = 0;
        for (int j = 0; j < glm.getNumberOfFixedEffects(); j++) count += glm.getFixedEffect(j).getDimension();
        double[] out = new double[count];
        int at = 0;
        for (int j = 0; j < glm.getNumberOfFixedEffects(); j++) {
            Parameter beta = glm.getFixedEffect(j);
            Parameter indicator = glm.getFixedEffectIndicator(j);
            DesignMatrix x = glm.getDesignMatrix(j);
            for (int c = 0; c < beta.getDimension(); c++) {
                double sum = 0.0;
                for (int row = 0; row < weighted.length; row++) sum += x.getParameterValue(row, c) * weighted[row];
                out[at + c] = indicator == null ? sum : sum * indicator.getParameterValue(c);
            }
            at += beta.getDimension();
        }
        return out;
    }

    private final String[] types;
    private final String typeAttribute;
    private final Map<String, Integer> typeIndex = new HashMap<String, Integer>();
    private final Integer unknownTipCode;

    public static final String DEFAULT_TYPE_ATTRIBUTE = "state";

    public static final Pattern TYPE_SEPARATOR = Pattern.compile("\\s+");

    public static void checkTypes(String[] types) {
        if (types.length == 0) throw new IllegalArgumentException("types must list at least one type label");
        Set<String> seen = new HashSet<String>();
        for (String label : types) {
            if (label.equals("?")) {
                throw new IllegalArgumentException("types cannot contain \"?\": it marks a tip of unknown type");
            }
            if (TYPE_SEPARATOR.matcher(label).find()) {
                throw new IllegalArgumentException("the type label \"" + label + "\" contains whitespace; a label "
                        + "becomes part of the log column names");
            }
            if (!seen.add(label)) {
                throw new IllegalArgumentException("types lists the label \"" + label + "\" more than once");
            }
        }
    }

    private static String[] checkedTypes(String[] types) {
        checkTypes(types);
        return types.clone();
    }

    private int[] tipCodes(int k) {
        synchronized (treeIndex) {
            if (tipCodes[k] != null) return tipCodes[k];
            Tree tree = trees[k];
            String name = tree.getId() != null ? tree.getId() : "(no id)";
            String labels = String.join(" ", types);
            int tips = tree.getExternalNodeCount();
            int[] codes = new int[tree.getNodeCount()];
            int unknown = 0;
            for (int t = 0; t < tips; t++) {
                NodeRef tip = tree.getExternalNode(t);
                Taxon taxon = tree.getNodeTaxon(tip);
                Object value = taxon.getAttribute(typeAttribute);
                if (value == null) {
                    throw new IllegalArgumentException("taxon " + taxon.getId() + " of tree " + name
                            + " has no attribute \"" + typeAttribute + "\": give it one of the types (" + labels
                            + ") or ? for unknown");
                }
                String label = value.toString().trim();
                if (label.equals("?")) {
                    if (unknownTipCode == null) {
                        throw new IllegalArgumentException("tips of unknown type (?) need a model of at most "
                                + MultiTypeBirthDeathLikelihood.MAX_TIP_SET_TYPES + " types; this one has "
                                + types.length);
                    }
                    codes[tip.getNumber()] = unknownTipCode;
                    unknown++;
                    continue;
                }
                Integer type = typeIndex.get(label);
                if (type == null) {
                    throw new IllegalArgumentException("taxon " + taxon.getId() + " of tree " + name + " has type \""
                            + label + "\" in attribute \"" + typeAttribute + "\", which is not one of the types ("
                            + labels + ")");
                }
                codes[tip.getNumber()] = type;
            }
            if (unknown == tips) {
                throw new IllegalArgumentException("every tip of tree " + name + " has an unknown type (?); at least "
                        + "one tip needs a type from types");
            }
            if (unknown > 0) {
                Logger.getLogger("dr.evomodel").info(getModelName() + ": tree " + name + " has " + unknown
                        + " of " + tips + " tips of unknown type (?); each sums over the " + types.length + " types");
            }
            tipCodes[k] = codes;
            return codes;
        }
    }

    String getTypeLabel(int type) { return types[type]; }

    public int getTypeCount() { return typeCount; }

    public int getEpochCount() { return epochCount; }

    public boolean isCladogenetic() { return cladogenetic; }

    MultiTypeBirthDeathLikelihood syncedCore(Tree tree) {
        int k = indexOf(tree);
        syncCurrent(k);
        return cores[k];
    }

    int[] getTipTypes(Tree tree) { return tipCodes(indexOf(tree)); }

    MultiTypeBirthDeathLikelihood historyPass(Tree tree) {
        int slot = preparedSlot(tree, true);
        if (slot < 0) {
            throw new ArithmeticException("the density is zero at this state; no type history can be drawn");
        }
        MultiTypeBirthDeathLikelihood core = cores[slot].javaCore();
        if (core.getTable() == null) {
            throw new ArithmeticException("the flow table could not be built at these rates");
        }
        double logL = core.calculateLogLikelihood(tree, tipCodes(slot));
        if (Double.isNaN(logL) || Double.isInfinite(logL)) {
            throw new ArithmeticException("log likelihood is not finite");
        }
        return core;
    }

    double[][] countEvents(Tree tree) {
        int k = preparedSlot(tree, true);
        if (k < 0) {
            throw new ArithmeticException("the density is zero at this state; no event counts can be read");
        }
        return cores[k].countEvents(tree, tipCodes(k));
    }

    @Override
    protected void handleModelChangedEvent(Model model, Object object, int index) {
        invalidateGradients();
        if (model == migrationGlm || model == r0AmongTypesGlm) {
            dropRates();
            fireModelChanged();
            return;
        }
        if (!(object instanceof TreeChangedEvent)) return;
        boolean known;
        synchronized (treeIndex) {
            known = treeIndex.containsKey(model);
        }
        if (!known) return;
        MultiTypeBirthDeathFlowTable built = builtTable();
        if (fixedMaxAge <= 0.0 && built != null && automaticMaxAge() != built.getMaxAge()) {
            dropRates();
            fireModelChanged();
        }
    }

    @Override
    protected void handleVariableChangedEvent(Variable variable, int index, Variable.ChangeType type) {
        invalidateGradients();
        if (isRateRole(variable)) dropRates();
    }

    private boolean isRateRole(Variable v) {
        return v == birthRate || v == deathRate || v == samplingRate || v == birthRateAmongTypes || v == r0 || v == d
                || v == s || v == r0AmongTypes || v == migrationRate || v == treatmentProbability
                || v == samplingProbability;
    }

    @Override
    protected void storeState() {
        synchronized (rateLock) {
            storedTable = table;
            storedTreatment = treatment;
            storedGeneration = generation;
            storedProfileMix = hasIntroductionProfile() ? profileMix() : null;
        }
        for (MultiTypeBirthDeathLikelihood core : cores) core.storeState();
        synchronized (gradientLock) {
            storedNaturalTrees = naturalTrees;
            storedNatural = natural;
            storedOriginTrees = originTrees;
            storedOriginDerivative = originDerivative;
            storedOriginKnown = originKnown;
            storedNodeTree = nodeTree;
            storedNodeAges = nodeAges;
        }
    }

    @Override
    protected void restoreState() {
        synchronized (rateLock) {
            table = storedTable;
            treatment = storedTreatment;
            generation = storedGeneration;
            keepStoredStemWeight(table, storedProfileMix);
        }
        for (MultiTypeBirthDeathLikelihood core : cores) core.restoreState();
        synchronized (gradientLock) {
            naturalTrees = storedNaturalTrees;
            natural = storedNatural;
            originTrees = storedOriginTrees;
            originDerivative = storedOriginDerivative;
            originKnown = storedOriginKnown;
            nodeTree = storedNodeTree;
            nodeAges = storedNodeAges;
        }
    }

    @Override
    protected void acceptState() {
        for (MultiTypeBirthDeathLikelihood core : cores) core.acceptState();
    }

    private static final Citation STADLER_BONHOEFFER_2013 = new Citation(new Author[]{new Author("T", "Stadler"),
            new Author("S", "Bonhoeffer")},
            "Uncovering epidemiological dynamics in heterogeneous host populations using phylogenetic methods", 2013,
            "Philosophical Transactions of the Royal Society B", 368, "20120198", "10.1098/rstb.2012.0198");

    private static final Citation KUHNERT_2016 = new Citation(new Author[]{new Author("D", "Kühnert"),
            new Author("T", "Stadler"), new Author("TG", "Vaughan"), new Author("AJ", "Drummond")},
            "Phylodynamics with migration: a computational framework to quantify population structure "
                    + "from genomic data", 2016, "Molecular Biology and Evolution", 33, 2102, 2116,
            "10.1093/molbev/msw064");

    @Override
    public Citation.Category getCategory() {
        return Citation.Category.TREE_PRIORS;
    }

    @Override
    public String getDescription() {
        return "Multi-type birth-death serial sampling model";
    }

    @Override
    public List<Citation> getCitations() {
        return Arrays.asList(STADLER_BONHOEFFER_2013, KUHNERT_2016);
    }
}
