/*
 * RateEpochBranchRateModel.java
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

package dr.evomodel.branchratemodel;

import dr.evolution.tree.NodeRef;
import dr.evolution.tree.Tree;
import dr.evomodelxml.branchratemodel.RateEpochBranchRateModelParser;
import dr.inference.model.Model;
import dr.inference.model.Parameter;
import dr.inference.model.Variable;

/**
 * Implements a model where time is broken into 'epochs' each with a different but
 * constant rate. Parameters can be used to sample transition times but it is up
 * to the user to keep them bounded and in strict order...
 *
 * @author Andrew Rambaut
 */
public class RateEpochBranchRateModel extends AbstractBranchRateModel implements HeightDifferentiableBranchRates {

    protected final Parameter[] timeParameters;
    protected final Parameter[] rateParameters;

    /**
     * The constructor. For an N-epoch model, there should be N rate paramters and N-1 transition times.
     *
     * @param timeParameters an array of transition time parameters
     * @param rateParameters an array of rate parameters
     */
    public RateEpochBranchRateModel(Parameter[] timeParameters,
                                    Parameter[] rateParameters) {

        super(RateEpochBranchRateModelParser.RATE_EPOCH_BRANCH_RATES);

        this.timeParameters = timeParameters;
        for (Parameter parameter : timeParameters) {
            addVariable(parameter);
        }

        this.rateParameters = rateParameters;
        for (Parameter parameter : rateParameters) {
            addVariable(parameter);
        }
    }

    public void handleModelChangedEvent(Model model, Object object, int index) {
        // nothing to do
    }

    protected void handleVariableChangedEvent(Variable variable, int index, Parameter.ChangeType type) {
        fireModelChanged();
    }

    protected void storeState() {
        // nothing to do
    }

    protected void restoreState() {
        // nothing to do
    }

    protected void acceptState() {
        // nothing to do
    }

    public double getBranchRate(final Tree tree, final NodeRef node) {

        NodeRef parent = tree.getParent(node);

        if (parent != null) {
            double height0 = tree.getNodeHeight(node);
            double height1 = tree.getNodeHeight(parent);
            int i = 0;

            double rate = 0.0;
            double lastHeight = height0;

            // First find the epoch which contains the node height
            while (i < timeParameters.length && height0 > timeParameters[i].getParameterValue(0)) {
                i++;
            }

            // Now walk up the branch until we reach the last epoch or the height of the parent
            while (i < timeParameters.length && height1 > timeParameters[i].getParameterValue(0)) {
                // add the rate for that epoch multiplied by the time spent at that rate
                rate += rateParameters[i].getParameterValue(0) * (timeParameters[i].getParameterValue(0) - lastHeight);
                lastHeight = timeParameters[i].getParameterValue(0);
                i++;
            }

            // Add that last rate segment
            rate += rateParameters[i].getParameterValue(0) * (height1 - lastHeight);

            // normalize the rate for the branch length
            return normalizeRate(rate / (height1 - height0));
        }
        throw new IllegalArgumentException("root node doesn't have a rate!");
    }

    protected double normalizeRate(double rate) {
        return rate;
    }

    /**
     * @return the rate of the epoch containing the given height, using the same epoch boundaries as
     * {@link #getBranchRate(Tree, NodeRef)}
     */
    public double getEpochRateAtHeight(double height) {
        int i = 0;
        while (i < timeParameters.length && height > timeParameters[i].getParameterValue(0)) {
            i++;
        }
        return rateParameters[i].getParameterValue(0);
    }

    // The branch rate is the time average rbar = I / L of the epoch rates over the branch, with
    // L = parentHeight - nodeHeight and I the integrated rate; dI/dParentHeight = r(parentHeight) and
    // dI/dNodeHeight = -r(nodeHeight). normalizeRate() is the identity here (see ContinuousEpochBranchRateModel).

    @Override
    public double getLogRateDerivativeWrtParentHeight(Tree tree, NodeRef node) {
        final double nodeHeight = tree.getNodeHeight(node);
        final double parentHeight = tree.getNodeHeight(tree.getParent(node));
        final double length = parentHeight - nodeHeight;
        if (length <= 0.0) {
            return 0.0;
        }
        final double averageRate = getBranchRate(tree, node);
        return (getEpochRateAtHeight(parentHeight) / averageRate - 1.0) / length;
    }

    @Override
    public double getLogRateDerivativeWrtNodeHeight(Tree tree, NodeRef node) {
        final double nodeHeight = tree.getNodeHeight(node);
        final double parentHeight = tree.getNodeHeight(tree.getParent(node));
        final double length = parentHeight - nodeHeight;
        if (length <= 0.0) {
            return 0.0;
        }
        final double averageRate = getBranchRate(tree, node);
        return (1.0 - getEpochRateAtHeight(nodeHeight) / averageRate) / length;
    }

}
