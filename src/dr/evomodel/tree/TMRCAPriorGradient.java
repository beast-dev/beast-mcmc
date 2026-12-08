/*
 * TMRCAPriorGradient.java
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

package dr.evomodel.tree;

import dr.evolution.tree.NodeRef;
import dr.evomodel.treedatalikelihood.discrete.NodeHeightProxyParameter;
import dr.inference.distribution.DistributionLikelihood;
import dr.inference.hmc.GradientWrtParameterProvider;
import dr.inference.hmc.HessianWrtParameterProvider;
import dr.inference.model.GradientProvider;
import dr.inference.model.Likelihood;
import dr.inference.model.Parameter;
import dr.xml.Reportable;

import java.util.ArrayList;
import java.util.List;

/**
 * Gradient of a univariate prior on one or more {@link TMRCAStatistic}s (a node-age calibration such as
 * a normalPrior or logNormalPrior on a tmrcaStatistic) with respect to the internal node heights.
 * <p>
 * The vector has the same layout as nodeHeightGradient and the skygrid gradient wrt nodeHeight, so it can be
 * added to them in a jointGradient that drives node-height HMC. Only the entry of the calibrated node
 * (the current MRCA, or its parent when the stem is included) is non-zero.
 *
 * @author Philippe Lemey
 */
public class TMRCAPriorGradient implements GradientWrtParameterProvider, HessianWrtParameterProvider, Reportable {

    private final DistributionLikelihood prior;
    private final GradientProvider distribution;
    private final List<TMRCAStatistic> statistics;
    private final TreeModel tree;
    private final Parameter parameter;

    public TMRCAPriorGradient(DistributionLikelihood prior, TreeModel tree) {
        this.prior = prior;
        this.tree = tree;

        if (!(prior.getDistribution() instanceof GradientProvider)) {
            throw new IllegalArgumentException("The distribution of prior '" + prior.getId()
                    + "' does not provide a gradient");
        }
        this.distribution = (GradientProvider) prior.getDistribution();

        this.statistics = new ArrayList<>();
        for (Object data : prior.getDataList()) {
            if (!(data instanceof TMRCAStatistic)) {
                throw new IllegalArgumentException("Prior '" + prior.getId()
                        + "' must apply only to tmrcaStatistics");
            }
            TMRCAStatistic statistic = (TMRCAStatistic) data;
            if (statistic.getTree() != tree) {
                throw new IllegalArgumentException("tmrcaStatistic '" + statistic.getStatisticName()
                        + "' is defined on a different tree");
            }
            statistics.add(statistic);
        }
        if (statistics.isEmpty()) {
            throw new IllegalArgumentException("Prior '" + prior.getId() + "' has no tmrcaStatistic");
        }

        this.parameter = new NodeHeightProxyParameter("internalNodeHeights", tree, true);
    }

    @Override
    public Likelihood getLikelihood() {
        return prior;
    }

    @Override
    public Parameter getParameter() {
        return parameter;
    }

    @Override
    public int getDimension() {
        return tree.getInternalNodeCount();
    }

    private int getIndex(NodeRef node) {
        if (tree.isExternal(node)) {
            throw new RuntimeException("A tmrcaStatistic in prior '" + prior.getId()
                    + "' refers to a tip; its height is not a node-height parameter");
        }
        return node.getNumber() - tree.getExternalNodeCount();
    }

    // d log p(x) / dx at the statistic's current value, x = (stat - offset) / scale
    private double getDerivativeWrtStatistic(TMRCAStatistic statistic) {
        final double scale = prior.getScale();
        final double x = (statistic.getStatisticValue(0) - prior.getOffset()) / scale;
        return distribution.getGradientLogDensity(new double[]{x})[0] / scale;
    }

    @Override
    public double[] getGradientLogDensity() {
        double[] gradient = new double[getDimension()];
        for (TMRCAStatistic statistic : statistics) {
            gradient[getIndex(statistic.getNode())] +=
                    getDerivativeWrtStatistic(statistic) * statistic.getDerivativeWrtNodeHeight();
        }
        return gradient;
    }

    @Override
    public double[] getDiagonalHessianLogDensity() {
        // second derivative of the univariate log density by central differences of its gradient
        // (the chain-rule factor dStat/dHeight is +/-1, so it squares to 1)
        double[] hessian = new double[getDimension()];
        final double scale = prior.getScale();
        for (TMRCAStatistic statistic : statistics) {
            final double x = (statistic.getStatisticValue(0) - prior.getOffset()) / scale;
            final double h = Math.max(Math.abs(x), 1.0) * 1E-6;
            final double up = distribution.getGradientLogDensity(new double[]{x + h})[0];
            final double down = distribution.getGradientLogDensity(new double[]{x - h})[0];
            hessian[getIndex(statistic.getNode())] += (up - down) / (2.0 * h) / (scale * scale);
        }
        return hessian;
    }

    @Override
    public double[][] getHessianLogDensity() {
        double[] diagonal = getDiagonalHessianLogDensity();
        double[][] hessian = new double[diagonal.length][diagonal.length];
        for (int i = 0; i < diagonal.length; i++) {
            hessian[i][i] = diagonal[i];
        }
        return hessian;
    }

    @Override
    public String getReport() {
        return "tmrcaPriorGradient." + prior.getId() + "\n" +
                GradientWrtParameterProvider.getReportAndCheckForError(this,
                        0.0, Double.POSITIVE_INFINITY, GradientWrtParameterProvider.TOLERANCE);
    }
}
