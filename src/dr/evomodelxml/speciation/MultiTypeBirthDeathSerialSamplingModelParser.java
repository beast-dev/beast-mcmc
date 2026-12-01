/*
 * MultiTypeBirthDeathSerialSamplingModelParser.java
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

package dr.evomodelxml.speciation;

import dr.evolution.util.Units;
import dr.evomodel.speciation.MultiTypeBirthDeathSerialSamplingModel;
import dr.evoxml.util.XMLUnits;
import dr.inference.distribution.GeneralizedLinearModel;
import dr.inference.distribution.LogLinearModel;
import dr.inference.model.Parameter;
import dr.xml.*;

import java.util.ArrayList;
import java.util.List;
import java.util.logging.Logger;

/**
 * @author Yucai Shao
 * @author Marc A. Suchard
 */
public class MultiTypeBirthDeathSerialSamplingModelParser extends AbstractXMLObjectParser {

    public static final String MULTI_TYPE_BIRTH_DEATH_SERIAL_MODEL = "multiTypeBirthDeathSerialSampling";
    public static final String TYPES = "types";
    public static final String TYPE_ATTRIBUTE = "typeAttribute";
    public static final String CONDITION_ON_SURVIVAL = "conditionOnSurvival";
    public static final String FINAL_SAMPLE_OFFSET = "finalSampleOffset";
    public static final String MAX_AGE = "maxAge";
    public static final String EXTINCTION_GRID_SIZE = "extinctionGridSize";
    public static final String CLUSTER_SIZE_THRESHOLD = "clusterSizeThreshold";
    public static final String BIRTH_RATE = "birthRate";
    public static final String DEATH_RATE = "deathRate";
    public static final String SAMPLING_RATE = "samplingRate";
    public static final String BIRTH_RATE_AMONG_TYPES = "birthRateAmongTypes";
    public static final String R0 = "R0";
    public static final String D = "D";
    public static final String S = "S";
    public static final String R0_AMONG_TYPES = "R0AmongTypes";
    public static final String MIGRATION_RATE = "migrationRate";
    public static final String TREATMENT_PROBABILITY = "treatmentProbability";
    public static final String SAMPLING_PROBABILITY = "samplingProbability";
    public static final String ROOT_FREQUENCIES = "rootFrequencies";
    public static final String INTRODUCTION_PROFILE = "introductionProfile";
    public static final String TYPE_FREQUENCIES = "typeFrequencies";
    public static final String WINDOW_START = "windowStart";
    public static final String WINDOW_END = "windowEnd";
    public static final String ORIGIN = "origin";
    public static final String NUM_GRID_POINTS = "numGridPoints";
    public static final String CUT_OFF = "cutOff";
    public static final String GRIDS = "grids";

    public String getParserName() {
        return MULTI_TYPE_BIRTH_DEATH_SERIAL_MODEL;
    }

    public Object parseXMLObject(XMLObject xo) throws XMLParseException {

        Units.Type units = XMLUnits.Utils.getUnitsAttr(xo);
        String id = xo.getId() != null ? xo.getId() : MULTI_TYPE_BIRTH_DEATH_SERIAL_MODEL;

        String typeList = xo.getStringAttribute(TYPES).trim();
        String[] types = typeList.isEmpty() ? new String[0]
                : MultiTypeBirthDeathSerialSamplingModel.TYPE_SEPARATOR.split(typeList);
        try {
            MultiTypeBirthDeathSerialSamplingModel.checkTypes(types);
        } catch (IllegalArgumentException iae) {
            throw new XMLParseException(iae.getMessage());
        }
        int k = types.length;
        int pairs = k * (k - 1);
        String typeAttribute = xo.getAttribute(TYPE_ATTRIBUTE,
                MultiTypeBirthDeathSerialSamplingModel.DEFAULT_TYPE_ATTRIBUTE);

        int e = 1;
        if (xo.hasChildNamed(NUM_GRID_POINTS)) {
            double v = single(xo, NUM_GRID_POINTS).getParameterValue(0);
            if ((int) v != v || v < 1) {
                throw new XMLParseException(NUM_GRID_POINTS + " must be a positive integer, not " + v);
            }
            e = (int) v;
        }
        double[] epochStarts = epochStarts(xo, e);

        boolean direct = xo.hasChildNamed(BIRTH_RATE);
        String[] otherForm = direct ? new String[]{R0, D, S, R0_AMONG_TYPES}
                : new String[]{BIRTH_RATE, DEATH_RATE, SAMPLING_RATE, BIRTH_RATE_AMONG_TYPES};
        for (String name : otherForm) {
            if (xo.hasChildNamed(name)) {
                throw new XMLParseException("give the rates in one form: <" + BIRTH_RATE + ">, <" + DEATH_RATE
                        + ">, <" + SAMPLING_RATE + "> and <" + BIRTH_RATE_AMONG_TYPES + ">, or <" + R0 + ">, <" + D
                        + ">, <" + S + "> and <" + R0_AMONG_TYPES + ">; <" + name + "> cannot be used with <"
                        + (direct ? BIRTH_RATE : R0) + ">");
            }
        }
        if (direct && !(xo.hasChildNamed(DEATH_RATE) && xo.hasChildNamed(SAMPLING_RATE))) {
            throw new XMLParseException("<" + BIRTH_RATE + "> needs <" + DEATH_RATE + "> and <" + SAMPLING_RATE + ">");
        }
        if (!direct && !(xo.hasChildNamed(D) && xo.hasChildNamed(S))) {
            throw new XMLParseException("<" + R0 + "> needs <" + D + "> and <" + S + ">");
        }

        String[] perType = direct ? new String[]{BIRTH_RATE, DEATH_RATE, SAMPLING_RATE} : new String[]{R0, D, S};
        Parameter treatmentProbability = optionalParameter(xo, TREATMENT_PROBABILITY);

        String crossName = direct ? BIRTH_RATE_AMONG_TYPES : R0_AMONG_TYPES;
        Object cross = xo.hasChildNamed(crossName) ? xo.getElementFirstChild(crossName) : null;
        Object migration = xo.hasChildNamed(MIGRATION_RATE) ? xo.getElementFirstChild(MIGRATION_RATE) : null;
        if (direct && migration instanceof GeneralizedLinearModel) {
            throw new XMLParseException("<" + MIGRATION_RATE + ">: a <glmModel> needs the epidemiological form (<" + R0
                    + ">, <" + D + ">, <" + S + ">)");
        }
        if (k >= 2) {
            checkGlm(crossName, cross, pairs, e);
            checkGlm(MIGRATION_RATE, migration, pairs, e);
        }

        Parameter samplingProbability = optionalParameter(xo, SAMPLING_PROBABILITY);
        Parameter rootFrequencies = optionalParameter(xo, ROOT_FREQUENCIES);
        Parameter origin = optionalParameter(xo, ORIGIN);

        double maxAge = xo.getAttribute(MAX_AGE, 0.0);
        if (xo.hasAttribute(MAX_AGE) && !(maxAge > 0.0)) {
            throw new XMLParseException(MAX_AGE + " must be positive, not " + maxAge);
        }
        if (Double.isInfinite(maxAge)) throw new XMLParseException(MAX_AGE + " must be finite, not " + maxAge);
        int extinctionGridSize = xo.getAttribute(EXTINCTION_GRID_SIZE, 0);
        if (xo.hasAttribute(EXTINCTION_GRID_SIZE) && extinctionGridSize < 1) {
            throw new XMLParseException(EXTINCTION_GRID_SIZE + " must be at least 1, not " + extinctionGridSize);
        }
        boolean condition = xo.getAttribute(CONDITION_ON_SURVIVAL, false);
        if (xo.hasAttribute(CONDITION_ON_SURVIVAL) && origin == null) {
            throw new XMLParseException(MultiTypeBirthDeathSerialSamplingModel.CONDITION_WITHOUT_ORIGIN);
        }
        double finalSampleOffset = xo.getAttribute(FINAL_SAMPLE_OFFSET, 0.0);
        int clusterSizeThreshold = xo.getAttribute(CLUSTER_SIZE_THRESHOLD, 0);
        if (xo.hasAttribute(CLUSTER_SIZE_THRESHOLD) && clusterSizeThreshold < 2) {
            throw new XMLParseException(MultiTypeBirthDeathSerialSamplingModel.THRESHOLD_BELOW_TWO
                    + clusterSizeThreshold);
        }
        String originWarning = null;
        if (origin != null && xo.hasAttribute(MAX_AGE)) {
            originWarning = checkOriginAgainstMaxAge(origin, maxAge, finalSampleOffset);
        }

        if (k >= 2) {
            nameDimensions(cross, types, e);
            nameDimensions(migration, types, e);
        }

        MultiTypeBirthDeathSerialSamplingModel model;
        XMLObject p = xo.hasChildNamed(INTRODUCTION_PROFILE) ? xo.getChild(INTRODUCTION_PROFILE) : null;
        double windowStart, windowEnd;
        try {
            windowStart = p != null && p.hasAttribute(WINDOW_START) ? p.getDoubleAttribute(WINDOW_START) : maxAge;
            windowEnd = p != null ? p.getAttribute(WINDOW_END, 0.0) : 0.0;
            Parameter typeFrequencies = p != null ? (Parameter) p.getElementFirstChild(TYPE_FREQUENCIES) : null;
            Double start = p != null && p.hasAttribute(WINDOW_START) ? Double.valueOf(windowStart) : null;
            if (direct) {
                model = new MultiTypeBirthDeathSerialSamplingModel(id, types, typeAttribute,
                        parameter(xo, BIRTH_RATE), parameter(xo, DEATH_RATE), parameter(xo, SAMPLING_RATE),
                        (Parameter) cross, (Parameter) migration, treatmentProbability, samplingProbability,
                        rootFrequencies, typeFrequencies, start, windowEnd, origin, condition, epochStarts,
                        finalSampleOffset, maxAge, extinctionGridSize, clusterSizeThreshold, units);
            } else {
                model = new MultiTypeBirthDeathSerialSamplingModel(id, types, typeAttribute,
                        parameter(xo, R0), parameter(xo, D), parameter(xo, S),
                        cross instanceof Parameter ? (Parameter) cross : null,
                        cross instanceof GeneralizedLinearModel ? (GeneralizedLinearModel) cross : null,
                        migration instanceof Parameter ? (Parameter) migration : null,
                        migration instanceof GeneralizedLinearModel ? (GeneralizedLinearModel) migration : null,
                        treatmentProbability, samplingProbability, rootFrequencies, typeFrequencies, start,
                        windowEnd, origin, condition, epochStarts, finalSampleOffset, maxAge, extinctionGridSize,
                        clusterSizeThreshold, units);
            }
        } catch (IllegalArgumentException iae) {
            throw new XMLParseException(iae.getMessage());
        }

        Logger logger = Logger.getLogger("dr.evomodel");
        logger.info("Using multi-type birth-death serial sampling model, " + k + " types: " + String.join(", ", types));
        logger.info("\tTip types from taxon attribute \"" + typeAttribute + "\"");
        List<String> rates = new ArrayList<String>();
        for (String name : perType) rates.add(name);
        if (cross != null) rates.add(crossName + (cross instanceof GeneralizedLinearModel ? " (log-linear GLM)" : ""));
        if (migration != null) {
            rates.add(MIGRATION_RATE + (migration instanceof GeneralizedLinearModel ? " (log-linear GLM)" : ""));
        }
        logger.info("\tRates: " + String.join(", ", rates));
        List<String> ambiguous = new ArrayList<String>();
        for (String name : perType) ambiguous.add(ambiguousShape(name, parameter(xo, name), k, e, false));
        ambiguous.add(ambiguousShape(TREATMENT_PROBABILITY, treatmentProbability, k, e, false));
        ambiguous.add(ambiguousShape(crossName, cross, pairs, e, true));
        ambiguous.add(ambiguousShape(MIGRATION_RATE, migration, pairs, e, true));
        for (String warning : ambiguous) if (warning != null) logger.info(warning);
        StringBuilder epochs = new StringBuilder("\tEpochs: ").append(e);
        if (e > 1) {
            epochs.append(", starting at ages");
            for (double start : epochStarts) epochs.append(" ").append(Double.toString(start));
        }
        logger.info(epochs.toString());
        if (origin != null) {
            logger.info("\tOrigin: " + (origin.getId() != null ? origin.getId()
                    : Double.toString(origin.getParameterValue(0))) + ", condition on survival: " + condition);
            if (originWarning != null) logger.info(originWarning);
        } else {
            logger.info("\tNo origin: the tree is conditioned on its root");
        }
        if (p != null) {
            logger.info("\tRoot types: introduction profile from age " + windowStart + " to " + windowEnd);
        } else {
            logger.info("\tRoot types: " + (rootFrequencies != null ? ROOT_FREQUENCIES : "uniform"));
        }
        if (clusterSizeThreshold > 0) {
            logger.info("\tCluster-size conditioning: at least " + clusterSizeThreshold + " tips");
        }
        logger.info("\tmaxAge: " + (xo.hasAttribute(MAX_AGE) ? Double.toString(maxAge) : "automatic"));
        logger.info("\tExtinction grid: " + (xo.hasAttribute(EXTINCTION_GRID_SIZE) ? extinctionGridSize + " cells"
                : "automatic"));
        logger.info("\tFinal sample offset: " + finalSampleOffset);
        if (model.isClusterForm() && !model.fixedRootFrequenciesExact()) {
            logger.info("\tWARNING: the cluster form with fixed root frequencies over more than one type approximates "
                    + "the root-conditioned likelihood; use <" + INTRODUCTION_PROFILE + ">");
        }
        return model;
    }

    private static String ambiguousShape(String name, Object child, int block, int e, boolean pair) {
        if (e < 2 || block != e || !(child instanceof Parameter) || ((Parameter) child).getDimension() != block) {
            return null;
        }
        String one = pair ? "one per ordered pair" : "one per type";
        return "WARNING: <" + name + "> has " + block + " values, as many as the " + (pair ? "ordered pairs" : "types")
                + " and as the epochs: they are read as " + one + ", the same in every epoch; for " + one
                + " and epoch give " + e * block + " values";
    }

    private static double[] epochStarts(XMLObject xo, int e) throws XMLParseException {
        if (xo.hasChildNamed(CUT_OFF)) single(xo, CUT_OFF);
        if (xo.hasChildNamed(GRIDS)) {
            double[] grids = parameter(xo, GRIDS).getParameterValues();
            if (grids.length != e) {
                throw new XMLParseException(GRIDS + " has " + grids.length + " values but " + NUM_GRID_POINTS + " is "
                        + e);
            }
            return grids;
        }
        double[] starts = new double[e];
        if (e == 1) return starts;
        if (!xo.hasChildNamed(CUT_OFF)) {
            throw new XMLParseException(NUM_GRID_POINTS + " is " + e + ": give <" + CUT_OFF + "> or <" + GRIDS + ">");
        }
        double cutOff = single(xo, CUT_OFF).getParameterValue(0);
        if (!(cutOff > 0.0) || Double.isInfinite(cutOff)) {
            throw new XMLParseException(CUT_OFF + " must be positive and finite, not " + cutOff);
        }
        for (int i = 1; i < e; i++) starts[i] = i * (cutOff / e);
        return starts;
    }

    private static void checkGlm(String name, Object child, int pairs, int e) throws XMLParseException {
        if (!(child instanceof GeneralizedLinearModel)) return;
        GeneralizedLinearModel glm = (GeneralizedLinearModel) child;
        if (!(glm instanceof LogLinearModel)) {
            throw new XMLParseException("<" + name + ">: the <glmModel> must have family=\"logLinear\"");
        }
        int rows = glm.getXBeta().length;
        if (rows != e * pairs) {
            throw new XMLParseException("<" + name + ">: the <glmModel> has " + rows + " rows; it needs "
                    + e * pairs + " (one per ordered pair of types, epoch by epoch)");
        }
    }

    private static void nameDimensions(Object child, String[] types, int e) {
        if (!(child instanceof Parameter)) return;
        Parameter p = (Parameter) child;
        int k = types.length;
        int pairs = k * (k - 1);
        int d = p.getDimension();
        if (d != pairs && d != e * pairs) return;
        String prefix = p.getId() != null ? p.getId() + "." : "";
        String[] names = new String[d];
        int at = 0;
        for (int epoch = 0; epoch < d / pairs; epoch++) {
            for (int i = 0; i < k; i++) {
                for (int j = 0; j < k; j++) {
                    if (i == j) continue;
                    names[at++] = prefix + types[i] + ".to." + types[j] + (d > pairs ? ".epoch" + (epoch + 1) : "");
                }
            }
        }
        p.setDimensionNames(names);
    }

    private static String checkOriginAgainstMaxAge(Parameter origin, double maxAge, double offset)
            throws XMLParseException {
        double limit = maxAge - offset;
        double value = origin.getParameterValue(0);
        if (value > limit) {
            throw new XMLParseException("the <" + ORIGIN + "> starts at " + value + ", above " + MAX_AGE + " - "
                    + FINAL_SAMPLE_OFFSET + " = " + limit + ": raise " + MAX_AGE + " or remove it");
        }
        double upper;
        try {
            upper = origin.getBounds().getUpperLimit(0);
        } catch (RuntimeException unbounded) {
            upper = Double.POSITIVE_INFINITY;
        }
        if (upper <= limit) return null;
        return "\tWARNING: with " + MAX_AGE + " " + maxAge + " an origin above " + limit + " has density zero; give "
                + "the <" + ORIGIN + "> parameter upper=\"" + limit + "\" to make that explicit";
    }

    private static Parameter parameter(XMLObject xo, String name) throws XMLParseException {
        return (Parameter) xo.getElementFirstChild(name);
    }

    private static Parameter single(XMLObject xo, String name) throws XMLParseException {
        Parameter p = parameter(xo, name);
        if (p.getDimension() != 1) {
            throw new XMLParseException("<" + name + "> has dimension " + p.getDimension() + "; it needs 1");
        }
        return p;
    }

    private static Parameter optionalParameter(XMLObject xo, String name) throws XMLParseException {
        return xo.hasChildNamed(name) ? parameter(xo, name) : null;
    }

    public String getParserDescription() {
        return "A multi-type birth-death serial-sampling tree prior with rates per type and per ordered pair of types.";
    }

    public Class getReturnType() {
        return MultiTypeBirthDeathSerialSamplingModel.class;
    }

    public XMLSyntaxRule[] getSyntaxRules() {
        return rules;
    }

    private static final String PER_TYPE = "1, K or E x K values (shared, per type, or per type and epoch)";
    private static final String PER_PAIR = "1, K(K-1) or E x K(K-1) values (shared, per ordered pair, or per pair "
            + "and epoch, source-major without the diagonal)";

    private static XMLSyntaxRule[] parameterRule() {
        return new XMLSyntaxRule[]{new ElementRule(Parameter.class)};
    }

    private static XMLSyntaxRule[] parameterOrGlmRule() {
        return new XMLSyntaxRule[]{new XORRule(new ElementRule(GeneralizedLinearModel.class),
                new ElementRule(Parameter.class))};
    }

    private final XMLSyntaxRule[] rules = {
            AttributeRule.newStringRule(TYPES, false,
                    "the K type labels in index order, separated by whitespace; unique and not ?"),
            AttributeRule.newStringRule(TYPE_ATTRIBUTE, true, "the taxon attribute with each tip's type, or ? if "
                    + "unknown (default " + MultiTypeBirthDeathSerialSamplingModel.DEFAULT_TYPE_ATTRIBUTE + ")"),
            AttributeRule.newBooleanRule(CONDITION_ON_SURVIVAL, true, "condition on at least one sample; needs an "
                    + ORIGIN + " (default false)"),
            AttributeRule.newDoubleRule(FINAL_SAMPLE_OFFSET, true, "the time from the most recent sample to the "
                    + "present (default 0)"),
            AttributeRule.newDoubleRule(MAX_AGE, true, "the oldest age the extinction grid covers (default "
                    + "automatic); a root or origin above it has density zero"),
            AttributeRule.newIntegerRule(EXTINCTION_GRID_SIZE, true, "the number of extinction grid steps (default "
                    + "automatic)"),
            AttributeRule.newIntegerRule(CLUSTER_SIZE_THRESHOLD, true, "only clusters of at least this many tips were "
                    + "kept, at least 2; needs treatmentProbability 1, samplingProbability 0 and no " + ORIGIN),
            new XORRule(
                    new ElementRule(BIRTH_RATE, parameterRule(), "the birth rate within each type: " + PER_TYPE),
                    new ElementRule(R0, parameterRule(), "the reproductive number within each type: " + PER_TYPE)),
            new ElementRule(DEATH_RATE, parameterRule(), "the death rate: " + PER_TYPE + "; needed with "
                    + BIRTH_RATE, true),
            new ElementRule(SAMPLING_RATE, parameterRule(), "the sampling rate: " + PER_TYPE + "; needed with "
                    + BIRTH_RATE, true),
            new ElementRule(BIRTH_RATE_AMONG_TYPES, parameterRule(), "the rate at which type i gives birth to type j: "
                    + PER_PAIR + "; with " + BIRTH_RATE + " only", true),
            new ElementRule(D, parameterRule(), "the become-uninfectious rate: " + PER_TYPE + "; needed with " + R0,
                    true),
            new ElementRule(S, parameterRule(), "the sampling proportion: " + PER_TYPE + "; needed with " + R0,
                    true),
            new ElementRule(R0_AMONG_TYPES, parameterOrGlmRule(), "the reproductive number from type i into type j: "
                    + PER_PAIR + ", or a log-linear glmModel; with " + R0 + " only", true),
            new ElementRule(MIGRATION_RATE, parameterOrGlmRule(), "the migration rate from type i to type j: "
                    + PER_PAIR + ", or with " + R0 + " a log-linear glmModel (default no migration)", true),
            new ElementRule(TREATMENT_PROBABILITY, parameterRule(), "the probability that a sampled lineage is "
                    + "removed: " + PER_TYPE + " (default 1)", true),
            new ElementRule(SAMPLING_PROBABILITY, parameterRule(), "the probability that a lineage at the present "
                    + "is sampled: 1 or K values (default 0)", true),
            new XORRule(
                    new ElementRule(ROOT_FREQUENCIES, parameterRule(), "the root type frequencies: K values (default "
                            + "uniform)"),
                    new ElementRule(INTRODUCTION_PROFILE, new XMLSyntaxRule[]{
                            AttributeRule.newDoubleRule(WINDOW_START, true, "the age of the oldest introduction "
                                    + "(default maxAge)"),
                            AttributeRule.newDoubleRule(WINDOW_END, true, "the age of the youngest introduction "
                                    + "(default 0)"),
                            new ElementRule(TYPE_FREQUENCIES, parameterRule(), "the introduction type mix: K or "
                                    + "E x K non-negative values")},
                            "the root prior from introductions over a time window; needs maxAge and no " + ORIGIN),
                    true),
            new ElementRule(ORIGIN, parameterRule(), "the time from the most recent sample back to the start of "
                    + "the process (default none: condition on the root)", true),
            new ElementRule(NUM_GRID_POINTS, parameterRule(), "the number of epochs E (default 1)", true),
            new XORRule(
                    new ElementRule(CUT_OFF, parameterRule(), "split [0, cutOff] into E equal epochs"),
                    new ElementRule(GRIDS, parameterRule(), "the E epoch start ages, from 0 and increasing"),
                    true),
            XMLUnits.SYNTAX_RULES[0]
    };
}
