/*
 * RelatedRatePairsParser.java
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

package dr.evomodelxml.substmodel;

import dr.evomodel.substmodel.RelatedRatePairs;
import dr.inference.model.Parameter;
import dr.inference.trace.LogFileTraces;
import dr.inference.trace.TraceException;
import dr.util.Transform;
import dr.xml.*;

import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.logging.Logger;

/**
 * Reads the rates of an asymmetric CTMC from the logs of earlier runs and lists the pairs of related rates that a
 * listedPairSwapOperator should swap (see {@link RelatedRatePairs}). A rate's value in a log is transform(logged
 * value), e.g. "squared" when the parameter holds theta and the rate is theta^2.
 * <pre>
 * &lt;relatedRatePairs id="swapPairs" threshold="0.1" burnin="0.2" transform="squared"&gt;
 *     &lt;parameter idref="rates"/&gt;                 (names the log columns: rates1, rates2, ...)
 *     &lt;log fileName="pilot1.rates.log"/&gt;
 *     &lt;log fileName="pilot2.rates.log"/&gt;
 * &lt;/relatedRatePairs&gt;
 *
 * &lt;listedPairSwapOperator weight="15"&gt;
 *     &lt;relatedRatePairs idref="swapPairs"/&gt;
 *     &lt;parameter idref="rates"/&gt;
 *     &lt;parameter idref="localScale"/&gt;
 * &lt;/listedPairSwapOperator&gt;
 * </pre>
 *
 * @author Marc A. Suchard
 */
public class RelatedRatePairsParser extends AbstractXMLObjectParser {

    private static final String PARSER_NAME = "relatedRatePairs";
    private static final String LOG = "log";
    private static final String FILE_NAME = "fileName";
    private static final String THRESHOLD = "threshold";
    private static final String BURNIN = "burnin";
    private static final String TRANSFORM = "transform";

    public String getParserName() {
        return PARSER_NAME;
    }

    public Object parseXMLObject(XMLObject xo) throws XMLParseException {

        Parameter rates = (Parameter) xo.getChild(Parameter.class);
        double threshold = xo.getAttribute(THRESHOLD, 0.1);
        double burnin = xo.getAttribute(BURNIN, 0.2);
        if (!(burnin >= 0.0 && burnin < 1.0)) {
            throw new XMLParseException(BURNIN + " must be a fraction in [0, 1)");
        }
        Transform transform = parseTransform(xo.getAttribute(TRANSFORM, "none"));

        List<double[]> meanRates = new ArrayList<>();
        StringBuilder files = new StringBuilder();
        for (XMLObject cxo : xo.getAllChildren(LOG)) {
            String fileName = cxo.getStringAttribute(FILE_NAME);
            meanRates.add(readMeans(fileName, rates, burnin, transform));
            files.append(files.length() > 0 ? ", " : "").append(fileName);
        }

        RelatedRatePairs pairs;
        try {
            pairs = new RelatedRatePairs(meanRates, threshold);
        } catch (IllegalArgumentException e) {
            throw new XMLParseException(e.getMessage());
        }
        if (pairs.getPairs().length == 0) {
            throw new XMLParseException("No related pair of rates has both means >= " + threshold + " in " + files);
        }

        Logger.getLogger("dr.evomodel").info("Related rate pairs from " + files + " (first " + burnin +
                " of each dropped): " + pairs.getActiveCount() + " of " + rates.getDimension() + " rates with mean >= " +
                threshold + " in at least one log, " + pairs.getPairs().length / 2 + " related pairs among them: " +
                pairs.getPairString());

        return pairs;
    }

    // Posterior mean of transform(value) for every dimension of rates, after dropping the first burnin of the states
    private static double[] readMeans(String fileName, Parameter rates, double burnin, Transform transform)
            throws XMLParseException {

        LogFileTraces traces = new LogFileTraces(fileName, new File(fileName));
        try {
            traces.loadTraces();
        } catch (TraceException | IOException e) {
            throw new XMLParseException("Cannot read " + fileName + ": " + e.getMessage());
        }
        traces.setBurnIn((long) (burnin * (traces.getMaxState() - traces.getFirstState())));
        if (traces.getStateCount() < 1) {
            throw new XMLParseException("No states left in " + fileName + " after burn-in");
        }

        Map<String, Integer> columns = new HashMap<>();
        for (int j = 0; j < traces.getTraceCount(); ++j) {
            columns.put(traces.getTraceName(j).trim(), j);
        }

        double[] means = new double[rates.getDimension()];
        for (int k = 0; k < means.length; ++k) {
            String name = rates.getDimensionName(k);
            Integer column = columns.get(name);
            if (column == null) {
                throw new XMLParseException("Column '" + name + "' can not be found in " + fileName);
            }
            List<Double> values = traces.getValues(column);
            double sum = 0.0;
            for (double v : values) {
                sum += transform == null ? v : transform.transform(v);
            }
            means[k] = sum / values.size();
        }
        return means;
    }

    private static Transform parseTransform(String name) throws XMLParseException {
        for (Transform.Type type : Transform.Type.values()) {
            if (name.equalsIgnoreCase(type.getName())) {
                Transform transform = type.getTransform();
                return transform instanceof Transform.NoTransform ? null : transform;
            }
        }
        throw new XMLParseException("Unrecognized transform type, " + name);
    }

    public String getParserDescription() {
        return "Lists the related pairs of asymmetric CTMC rates that are active in the logs of earlier runs, for a " +
                "listedPairSwapOperator";
    }

    public Class getReturnType() {
        return RelatedRatePairs.class;
    }

    public XMLSyntaxRule[] getSyntaxRules() {
        return rules;
    }

    private final XMLSyntaxRule[] rules = {
            AttributeRule.newDoubleRule(THRESHOLD, true, "minimum posterior mean rate of an active rate; default 0.1"),
            AttributeRule.newDoubleRule(BURNIN, true, "fraction of each log's states to drop; default 0.2"),
            AttributeRule.newStringRule(TRANSFORM, true, "rate = transform(logged value); default none"),
            new ElementRule(Parameter.class, "the rates parameter, whose dimension names are the log's columns"),
            new ElementRule(LOG, new XMLSyntaxRule[]{
                    AttributeRule.newStringRule(FILE_NAME, false, "a log of the rates from an earlier run"),
            }, 1, Integer.MAX_VALUE),
    };
}
