/*
 * AbstractBeagleGradientDelegate.java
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

package dr.evomodel.treedatalikelihood.preorder;

import beagle.Beagle;
import beagle.BeaglePartialsType;
import dr.evolution.alignment.PatternList;
import dr.evolution.tree.*;
import dr.evomodel.siteratemodel.SiteRateModel;
import dr.evomodel.treedatalikelihood.*;
import dr.evomodel.treedatalikelihood.discrete.discretetreedataLikelihood.PreOrderMessageProvider;
import dr.inference.model.Model;
import dr.math.matrixAlgebra.WrappedVector;

import java.util.Arrays;
import java.util.List;

/**
 * AbstractBeagleGradientDelegate - interface for a plugin delegate for data simulation on a tree.
 *
 * @author Xiang Ji
 * @author Marc Suchard
 */
public abstract class AbstractBeagleGradientDelegate extends ProcessSimulationDelegate.AbstractDelegate
        implements PreOrderMessageProvider {

    private static final String GRADIENT_TRAIT_NAME = "Gradient";
    private static final String HESSIAN_TRAIT_NAME = "Hessian";

    protected AbstractBeagleGradientDelegate(String name,
                                             Tree tree,
                                             BeagleDataLikelihoodDelegate likelihoodDelegate) {
        super(name, tree);
        this.tree = tree;
        this.likelihoodDelegate = likelihoodDelegate;
        this.beagle = likelihoodDelegate.getBeagleInstance();
        this.preOrderType = getPreOrderType();
        if (preOrderType.getBeagleType() == BeaglePartialsType.TOP) {
            BeagleFunctionality.checkMatrixVectorSupported("Top pre-order partials (exact adjoint gradients and " +
                    "Hessians: mode=\"exact\" or \"exactSpectral\", exactLogCtmcRateGradient or exactLogCtmcRateHessian; " +
                    "discretePreOrderReport of type \"top\", the default, or \"top-spectral\")");
        }

        assert (this.likelihoodDelegate.isUsePreOrder()); /// TODO: reinitialize beagle instance if usePreOrder = false

        this.evolutionaryProcessDelegate = likelihoodDelegate.getEvolutionaryProcessDelegate();
        this.epochProcessDelegate = (evolutionaryProcessDelegate instanceof EpochEvolutionaryProcessDelegate) ?
                (EpochEvolutionaryProcessDelegate) evolutionaryProcessDelegate : null;

        // BOTTOM_SPECTRAL/TOP_SPECTRAL drive the exact same operations as BOTTOM/TOP (see vectorizeNodeOperations);
        // the "spectral" distinction is a caller-side eigenbasis rotation of the raw partial (getPreorderPartials()),
        // orthogonal to how it was computed here, and to whether there are augmented epoch nodes.
        this.siteRateModel = likelihoodDelegate.getSiteRateModel();

        this.patternCount = likelihoodDelegate.getPatternList().getPatternCount();
        this.stateCount = likelihoodDelegate.getPatternList().getDataType().getStateCount();
        this.categoryCount = siteRateModel.getCategoryCount();

        this.patternList = likelihoodDelegate.getPatternList();

        likelihoodDelegate.addModelListener(this);
        likelihoodDelegate.addModelRestoreListener(this);

        this.substitutionProcessKnown = false;
    }

    @Override
    public EpochEvolutionaryProcessDelegate getEpochProcessDelegate() {
        return epochProcessDelegate;
    }

    @Override
    public int getStateCount() { return stateCount; }

    @Override
    public int getPatternCount() { return patternCount; }

    @Override
    public int getCategoryCount() { return categoryCount; }

    @Override
    public void getPreorderPartials(int nodeNumber, DiscretePartialsType type, double[] out) {

        assert out.length >= categoryCount * patternCount * stateCount;

        if (type == preOrderType) {
            beagle.getPartials(getPreOrderPartialIndex(nodeNumber), Beagle.NONE, out);
        } else {
            Arrays.fill(out, 0.0);
        }
    }

    protected DiscretePartialsType getPreOrderType() {
        return DiscretePartialsType.BOTTOM;
    }

    abstract protected int getGradientLength();

    private void printMatrix(double[] matrix) {
        for (int rate = 0; rate < siteRateModel.getCategoryCount(); ++rate) {

            System.err.println("\nRate = " + rate);
            for (int i = 0; i < stateCount; ++i) {
                double[] row = new double[stateCount];
                System.arraycopy(matrix, rate * stateCount * stateCount + i * stateCount,
                        row, 0, stateCount);
                System.err.println(new WrappedVector.Raw(row));
            }
        }
    }

    private void debugMatrixTranspose(final int[] operations) {

        double[] matrix = new double[stateCount * stateCount * siteRateModel.getCategoryCount()];
        int matrixIndex = operations[4];
        beagle.getTransitionMatrix(matrixIndex, matrix);

        printMatrix(matrix);

        int destination = 1;

        beagle.transposeTransitionMatrices(new int[]{ matrixIndex }, new int[]{ destination }, 1);
        beagle.getTransitionMatrix(destination, matrix);

        printMatrix(matrix);
    }

    private static final boolean DEBUG_TRANSPOSE = false;

    @Override
    public void simulate(final int[] operations, final int operationCount,
                         final int rootNodeNumber) {
        //This function updates preOrder Partials for all nodes
        this.simulateRoot(rootNodeNumber);

        if (DEBUG_TRANSPOSE) { debugMatrixTranspose(operations); }

        if (preOrderType.getBeagleType() == BeaglePartialsType.BOTTOM) {
            // in every BEAGLE; from 4.2.0 the same as updatePrePartials_v5 with BOTTOM
            beagle.updatePrePartials(operations, operationCount, Beagle.NONE);
        } else {
            beagle.updatePrePartials_v5(operations, operationCount, Beagle.NONE, BeaglePartialsType.TOP);
        }

        if (gradient == null) {
            gradient = new double[getGradientLength()];
        }

        getNodeDerivatives(tree, gradient, null);

        if (COUNT_TOTAL_OPERATIONS) {
            ++simulateCount;
            updatePrePartialCount += operationCount;
        }
    }

    @Override
    public void setupStatistics() {
        throw new RuntimeException("Not used (?) with BEAGLE");
    }

    @Override
    protected void simulateRoot(int rootNumber) {
        //This function sets preOrderPartials at Root for now.
        final double[] frequencies = evolutionaryProcessDelegate.getRootStateFrequencies();
        double[] rootPreOrderPartial = new double[stateCount * patternCount * categoryCount];
        for (int i = 0; i < patternCount * categoryCount; ++i) {
            System.arraycopy(frequencies, 0, rootPreOrderPartial, i * stateCount, stateCount);
        }

        beagle.setPartials(getPreOrderPartialIndex(rootNumber), rootPreOrderPartial);
    }

    @Override
    protected void simulateNode(int v0, int v1, int v2, int v3, int v4) {
        throw new RuntimeException("Not used with BEAGLE");
    }

    protected String getGradientTraitName() {
        return GRADIENT_TRAIT_NAME;
    }

    protected String getHessianTraitName() {
        return HESSIAN_TRAIT_NAME;
    }

    double[] getHessian(Tree tree, NodeRef node) {

        //update all preOrder partials first
        simulationProcess.cacheSimulatedTraits(node);

        double[] second = new double[getGradientLength()];
        getNodeDerivatives(tree, null, second);

        return second;
    }

    protected double[] getGradient(NodeRef node) {

        if (COUNT_TOTAL_OPERATIONS) {
            ++getTraitCount;
        }

        //update all preOrder partials first
        simulationProcess.cacheSimulatedTraits(node);

        // Partials scaled with stale factors (the dynamic rescaling scheme reuses them) can overflow in the pre-order
        // traversal, though the likelihood is finite; then both traversals run again with fresh scale factors
        if (!isFinite(gradient) && likelihoodDelegate.recomputeScaleFactorsNextEvaluation()) {
            simulationProcess.recomputeSimulatedTraits(node);
        }
        return gradient.clone();
    }

    private static boolean isFinite(double[] values) {
        for (double value : values) {
            if (!Double.isFinite(value)) {
                return false;
            }
        }
        return true;
    }

    abstract protected void getNodeDerivatives(Tree tree, double[] first, double[] second);

    protected int getFirstDerivativeMatrixBufferIndex(int nodeNum) {
        return evolutionaryProcessDelegate.getInfinitesimalMatrixBufferIndex(nodeNum);
    }

    protected int getSecondDerivativeMatrixBufferIndex(int nodeNum) {
        return evolutionaryProcessDelegate.getInfinitesimalSquaredMatrixBufferIndex(nodeNum);
    }

    @Override
    public void modelChangedEvent(Model model, Object object, int index) {
        substitutionProcessKnown = false;
    }

    @Override
    public void modelRestored(Model model) {
        substitutionProcessKnown = false;
    }

    @Override
    public int vectorizeNodeOperations(List<NodeOperation> nodeOperations, int rootNodeNumber, int[] operations) {
        if (preOrderType == DiscretePartialsType.BOTTOM) {
            return vectorizeNodeOperationsBottom(nodeOperations, operations);
        } else if (preOrderType == DiscretePartialsType.TOP) {
            return vectorizeNodeOperationsTop(nodeOperations, rootNodeNumber, operations);
        } else if (preOrderType == DiscretePartialsType.BOTTOM_SPECTRAL) {
            return vectorizeNodeOperationsBottom(nodeOperations, operations);
        } else if (preOrderType == DiscretePartialsType.TOP_SPECTRAL) {
            return vectorizeNodeOperationsTop(nodeOperations, rootNodeNumber, operations);
        } else {
            throw new RuntimeException("Not yet implemented");
        }
    }

    private int vectorizeNodeOperationsBottom(List<NodeOperation> nodeOperations, int[] operations) {
        int k = 0;
        for (NodeOperation tmpNodeOperation : nodeOperations) {
            //nodeNumber = ParentNodeNumber, leftChild = nodeNumber, rightChild = siblingNodeNumber
            operations[k++] = getPreOrderPartialIndex(tmpNodeOperation.getLeftChild());
            operations[k++] = Beagle.NONE;
            operations[k++] = getParentScaleIndex(tmpNodeOperation.getNodeNumber());
            operations[k++] = getPreOrderPartialIndex(tmpNodeOperation.getNodeNumber());
            operations[k++] = evolutionaryProcessDelegate.getMatrixIndex(tmpNodeOperation.getLeftChild());
            operations[k++] = getSiblingPartialIndex(tmpNodeOperation);
            operations[k++] = getSiblingMatrixIndex(tmpNodeOperation);
        }
        return nodeOperations.size();
    }

    /**
     * @return the parent's scale factors, by which BEAGLE divides the node's pre-order partials if it can. They then stay in
     * range however deep the node is, and the adjoint needs no correction for the rescaled post-order partials.
     */
    private int getParentScaleIndex(int parentNumber) {
        return likelihoodDelegate.isPreOrderScaleReadSupported() ?
                likelihoodDelegate.getNodeIndividualScaleBufferIndex(parentNumber) : Beagle.NONE;
    }

    /**
     * A degree-2 node has no sibling. As for the post-order operations, the sibling is Beagle.NONE.
     */
    private int getSiblingPartialIndex(NodeOperation operation) {
        return (operation.getRightChild() == NodeOperation.NO_CHILD) ?
                Beagle.NONE : getPostOrderPartialIndex(operation.getRightChild());
    }

    private int getSiblingMatrixIndex(NodeOperation operation) {
        return (operation.getRightChild() == NodeOperation.NO_CHILD) ?
                Beagle.NONE : evolutionaryProcessDelegate.getMatrixIndex(operation.getRightChild());
    }

    private int vectorizeNodeOperationsTop(List<NodeOperation> nodeOperations, int rootNodeNumber, int[] operations) {
        final boolean scaling = likelihoodDelegate.isUsingScaleFactors();
        // the buffers of negated ancestor factors are for a BEAGLE that cannot divide by the parents' factors
        final boolean correctGradient = scaling && !likelihoodDelegate.isPreOrderScaleReadSupported();
        if (correctGradient) {
            initializeScaleBufferTracking();
        }

        int k = 0;
        for (NodeOperation tmpNodeOperation : nodeOperations) {
            //nodeNumber = ParentNodeNumber, leftChild = nodeNumber, rightChild = siblingNodeNumber
            final int nodeNumber = tmpNodeOperation.getLeftChild();
            final int parentNumber = tmpNodeOperation.getNodeNumber();

            operations[k++] = getPreOrderPartialIndex(nodeNumber);
            operations[k++] = Beagle.NONE;
            operations[k++] = getParentScaleIndex(parentNumber);
            operations[k++] = getPreOrderPartialIndex(parentNumber);
            operations[k++] = (parentNumber == rootNodeNumber) ? Beagle.NONE :
                    evolutionaryProcessDelegate.getMatrixIndex(parentNumber);
            operations[k++] = getSiblingPartialIndex(tmpNodeOperation);
            operations[k++] = getSiblingMatrixIndex(tmpNodeOperation);

            if (correctGradient) {
                buildNegAncestorCumulativeScaleBuffer(nodeNumber, parentNumber);
            }
        }
        return nodeOperations.size();
    }

    /**
     * For beagleCalculateAdjointCrossProductDerivative's rescaling correction
     * (see its contract in beagle.h), a branch X's needed correction term
     * postCum(X) + preCum(X) - rootCumLog collapses (by induction on tree
     * depth -- see TODO.md's "Adjoint gradient also ignores rescaling" entry
     * for the derivation) to a single quantity:
     *
     *   -ancestorCum(X),  where ancestorCum(X) = ancestorCum(parent(X)) + s(parent(X))
     *                     and s(n) = node n's own individual log-scale (0 if
     *                     unrescaled), ancestorCum(root) = 0.
     *
     * i.e. the negated sum of every ANCESTOR's (not X's own, not any
     * descendant's or sibling's) individual rescaling. This is exactly what
     * gets passed as preScaleIndices below, with postScaleIndices/
     * cumulativeScaleIndex left at NONE -- no separate post-order-cumulative
     * or root-cumulative bookkeeping is needed at all.
     *
     * Because ancestorCum only ever extends the PARENT's already-built value
     * by exactly one term, it can be built with a single copyScaleFactors +
     * single-element beagleRemoveScaleFactors call (removeScaleFactors
     * subtracts, giving the needed negation directly) referencing only the
     * parent's own already-materialized buffer -- unlike a genuine multi-term
     * cumulative sum, this never requires accumulating a growing flat list
     * (beagleAccumulateScaleFactors's inputs must be raw individual buffers,
     * so an already-cumulative one can't be fed into it -- not an issue here
     * since each step only ever adds the parent's single raw individual
     * buffer, never a whole subtree's worth). When the parent itself wasn't
     * rescaled, X's buffer index is just the parent's, reused directly with
     * no materialization at all. Either way this is O(1) buffer ops per node.
     */
    private void initializeScaleBufferTracking() {
        if (scaleBufferBase < 0) {
            scaleBufferBase = likelihoodDelegate.getScaleBufferCount();
        }
        negAncestorCumulativeScaleBufferIndex = new int[tree.getNodeCount() +
                ((epochProcessDelegate == null) ? 0 : epochProcessDelegate.getAugmentedNodeRegistry().getCapacity())];
        Arrays.fill(negAncestorCumulativeScaleBufferIndex, Beagle.NONE);
    }

    private void buildNegAncestorCumulativeScaleBuffer(int nodeNumber, int parentNumber) {
        // parentNumber was already processed earlier in this same top-down
        // traversal, so negAncestorCumulativeScaleBufferIndex[parentNumber] is
        // already set (still Beagle.NONE, its initialized default, if
        // parentNumber is the root -- root's own entry is never written).
        int parentNegAncestorCum = negAncestorCumulativeScaleBufferIndex[parentNumber];
        int parentIndividual = likelihoodDelegate.getNodeIndividualScaleBufferIndex(parentNumber);
        if (parentIndividual == Beagle.NONE) {
            // parent itself wasn't rescaled: X inherits exactly what the parent inherited
            negAncestorCumulativeScaleBufferIndex[nodeNumber] = parentNegAncestorCum;
        } else {
            int slot = scaleBufferBase + nodeNumber;
            // rebuilt only when its inputs changed: the slot keeps its contents between gradients
            if (!likelihoodDelegate.isNegAncestorScaleBufferCurrent(slot, parentNegAncestorCum, parentIndividual)) {
                if (parentNegAncestorCum != Beagle.NONE) {
                    beagle.copyScaleFactors(slot, parentNegAncestorCum);
                } else {
                    beagle.resetScaleFactors(slot);
                }
                beagle.removeScaleFactors(new int[]{parentIndividual}, 1, slot);
                likelihoodDelegate.markNegAncestorScaleBufferBuilt(slot, parentNegAncestorCum, parentIndividual);
            }
            negAncestorCumulativeScaleBufferIndex[nodeNumber] = slot;
        }
    }

    /** @return the negated cumulative (LOG) sum of every ancestor's own
     * individual rescaling (see buildNegAncestorCumulativeScaleBuffer), or
     * Beagle.NONE if no ancestor of nodeNumber was ever rescaled. Only valid
     * after simulate() has run for the current tree/model state. */
    protected int getNegAncestorCumulativeScaleBufferIndex(int nodeNumber) {
        return (negAncestorCumulativeScaleBufferIndex == null) ? Beagle.NONE : negAncestorCumulativeScaleBufferIndex[nodeNumber];
    }

    @Override
    public int getSingleOperationSize() {
        return Beagle.OPERATION_TUPLE_SIZE;
    }

    protected int getPostOrderPartialIndex(final int nodeNumber) {
        return likelihoodDelegate.getPartialBufferIndex(nodeNumber);
    }

    protected int getPreOrderPartialIndex(final int nodeNumber) {
        return likelihoodDelegate.getPreOrderPartialIndex(nodeNumber);
    }

    @Override
    public String toString() {
        if (COUNT_TOTAL_OPERATIONS) {

            return "\tsimulateCount = " + simulateCount + "\n" +
                    "\tgetTraitCount = " + getTraitCount + "\n" +
                    "\tupPrePartialCount = " + updatePrePartialCount + "\n";

        } else {
            return super.toString();
        }
    }
    // **************************************************************
    // INSTANCE VARIABLES
    // **************************************************************

    protected final BeagleDataLikelihoodDelegate likelihoodDelegate;
    protected final Beagle beagle;
    protected EvolutionaryProcessDelegate evolutionaryProcessDelegate;
    protected final EpochEvolutionaryProcessDelegate epochProcessDelegate; // null without augmented epoch nodes
    protected final SiteRateModel siteRateModel;
    protected final PatternList patternList;
    protected final DiscretePartialsType preOrderType;

    protected final int patternCount;
    protected final int stateCount;
    protected final int categoryCount;

    protected double[] gradient;

    protected boolean substitutionProcessKnown;
    protected Tree tree;

    // Rescaling-correction bookkeeping for beagleCalculateAdjointCrossProductDerivative
    // (see initializeScaleBufferTracking); by node number, rebuilt every simulate() call.
    private int scaleBufferBase = -1;
    private int[] negAncestorCumulativeScaleBufferIndex;

    private static final boolean COUNT_TOTAL_OPERATIONS = true;
    final boolean DEBUG = false;
    private long simulateCount = 0;
    private long getTraitCount = 0;
    private long updatePrePartialCount = 0;
}
