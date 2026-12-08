/*
 * ContinuousEpochBranchRateModel.java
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

import dr.inference.model.Parameter;
import dr.inference.model.Variable;

/**
 * @author Marc Suchard
 */
public class ContinuousEpochBranchRateModel extends RateEpochBranchRateModel {

    /**
     * The constructor. For an N-epoch model, there should be N rate paramters and N-1 transition times.
     *
     * @param timeParameters an array of transition time parameters
     * @param rateParameters an array of rate parameters
     */
    public ContinuousEpochBranchRateModel(Parameter[] timeParameters, Parameter[] rateParameters, Parameter rootHeight) {
        super(timeParameters, rateParameters);
        this.rootHeight = rootHeight;
        addVariable(rootHeight);
        normalizationKnown = false;
    }

    protected void handleVariableChangedEvent(Variable variable, int index, Parameter.ChangeType type) {
        super.handleVariableChangedEvent(variable, index, type);
        normalizationKnown = false;
    }

    private void normalize() {
        normalization = 0.0;
        double startTime = 0.0;
        double endTime = rootHeight.getParameterValue(0);
        int j = 0;
        while( j < timeParameters.length && endTime > timeParameters[j].getParameterValue(0)) {
            final double nextTime = timeParameters[j].getParameterValue(0);
            normalization += (nextTime - startTime) * rateParameters[j].getParameterValue(0);
            startTime = nextTime;
            j++;
        }
        normalization += (endTime - startTime) * rateParameters[j].getParameterValue(0);
    }

    protected void storeState() {
        savedNormalization = normalization;
    }

    protected void restoreState() {
        normalization = savedNormalization;
    }

    protected double normalizeRate(double rate) {
        if (!normalizationKnown)
            normalize();
        return rate / normalization;
    }

    // The normalization depends on the root height, so every branch rate depends on a height other than its
    // own two ends; that is not expressible per branch end.

    @Override
    public double getLogRateDerivativeWrtParentHeight(dr.evolution.tree.Tree tree, dr.evolution.tree.NodeRef node) {
        throw new UnsupportedOperationException("Node-height derivatives are not implemented for continuously " +
                "normalized epoch rates");
    }

    @Override
    public double getLogRateDerivativeWrtNodeHeight(dr.evolution.tree.Tree tree, dr.evolution.tree.NodeRef node) {
        throw new UnsupportedOperationException("Node-height derivatives are not implemented for continuously " +
                "normalized epoch rates");
    }

    private Parameter rootHeight;
    private double normalization;
    private double savedNormalization;
    private boolean normalizationKnown;
}
