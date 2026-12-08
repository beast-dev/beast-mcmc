/*
 * HeightDifferentiableBranchRates.java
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

package dr.evomodel.branchratemodel;

import dr.evolution.tree.NodeRef;
import dr.evolution.tree.Tree;

/**
 * Branch rates that depend on the heights of the two nodes bounding the branch, such as a time-averaged
 * epoch rate. Node-height gradients need these derivatives because the expected number of substitutions on
 * a branch, rate * (parentHeight - nodeHeight), then changes through the rate as well as through the length.
 * <p>
 * Implementations whose rate depends on heights other than the branch's own two ends must not implement this.
 *
 * @author Philippe Lemey
 */
public interface HeightDifferentiableBranchRates {

    /**
     * @return d log(rate of the branch above node) / d(height of the parent of node)
     */
    double getLogRateDerivativeWrtParentHeight(Tree tree, NodeRef node);

    /**
     * @return d log(rate of the branch above node) / d(height of node)
     */
    double getLogRateDerivativeWrtNodeHeight(Tree tree, NodeRef node);
}
