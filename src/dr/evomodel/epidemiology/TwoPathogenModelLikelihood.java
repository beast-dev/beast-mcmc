package dr.evomodel.epidemiology;

import dr.evolution.tree.NodeRef;
import dr.evomodel.tree.TreeModel;
import dr.inference.model.AbstractModelLikelihood;
import dr.inference.model.Model;
import dr.inference.model.Variable;

public class TwoPathogenModelLikelihood extends AbstractModelLikelihood {

    private final TwoPathogenModel twoPathogenModel;
    private boolean likelihoodKnown = false;
    private final CompartmentalModelSimulator simulator;
    private final TreeModel treeModelOne;
    private final TreeModel treeModelTwo;
    private final double mostRecentSamplingDateOne;
    private final double mostRecentSamplingDateTwo;
    private final int numGridPoints;
    private final double intervalWidth;
    private final int[][] lineageCounts = new int[2][];
    private static final boolean VERIFY_LINEAGE_COUNTS = false;

    public TwoPathogenModelLikelihood(TwoPathogenModel twoPathogenModel,
                                      CompartmentalModelSimulator simulator,
                                      TreeModel treeModelOne,
                                      TreeModel treeModelTwo) {

        super("TwoPathogenModelLikelihood");

        this.twoPathogenModel = twoPathogenModel;
        this.simulator = simulator;
        this.treeModelOne = treeModelOne;
        this.treeModelTwo = treeModelTwo;
        this.mostRecentSamplingDateOne = twoPathogenModel.mostRecentSamplingDateOne;
        this.mostRecentSamplingDateTwo = twoPathogenModel.mostRecentSamplingDateTwo;
        this.numGridPoints = twoPathogenModel.numGridPoints;
        this.intervalWidth = twoPathogenModel.cutOff / numGridPoints;
        addModel(twoPathogenModel);
        addModel(treeModelOne);
        addModel(treeModelTwo);
        // make sure initial lineage counts are provided to simulator
        updateLineageCounts();

        // run stochastic simulator until we get a valid initial trajectory
        if (simulator.enforceLineageCountConstraint()) {
            int maxAttempts = 100000;
            int attempts = 0;
            while (true) {
                simulator.simulateTrajectory();
                attempts++;
                if (!simulator.isLineageConstraintViolated()) break;
                if (attempts >= maxAttempts) {
                    throw new RuntimeException(
                            "Could not find a valid initial trajectory after " + attempts
                                    + " attempts. The trajectory holds fewer infected individuals "
                                    + "than the tree holds lineages at some grid point.");
                }
            }
            System.out.println("Found valid initial trajectory after " + attempts
                    + " attempt" + (attempts == 1 ? "" : "s") + ".");
        } else {
            simulator.simulateTrajectory();
            if (simulator.getLineageViolationCount() > 0) {
                System.out.println(String.format(
                        "Note: the deterministic trajectory holds fewer infected individuals "
                                + "than the tree holds lineages at %d grid point(s); worst shortfall "
                                + "%.2f at index %d for pathogen %d. This is expected near the tree "
                                + "root and is not treated as invalid, but a large or widespread "
                                + "shortfall indicates the trees are poorly matched to the trajectory.",
                        simulator.getLineageViolationCount(),
                        simulator.getWorstLineageShortfall(),
                        simulator.getWorstLineageIndex(),
                        simulator.getWorstLineagePathogen() + 1));
            }
        }
    }

    private void updateLineageCounts(){
        //int[][] lineageCounts = new int[2][numGridPoints];
        lineageCounts[0] = computeLineageCounts(treeModelOne, mostRecentSamplingDateOne);
        lineageCounts[1] = computeLineageCounts(treeModelTwo, mostRecentSamplingDateTwo);
        simulator.setLineageCounts(lineageCounts);

        //System.out.println("Lineage counts:");
        //for (int k = 0; k < numGridPoints; k++) {
        //    System.out.println("Grid point " + k + ": pathogen1=" +
        //            lineageCounts[0][k] + " pathogen2=" + lineageCounts[1][k]);
        //}
    }

    /*
    private int[] computeLineageCounts(TreeModel treeModel, double mostRecentSamplingDate){
        int[] lineageCounts = new int[numGridPoints];
        double mostRecentDate = Math.max(mostRecentSamplingDateOne, mostRecentSamplingDateTwo);
        double cutOff = twoPathogenModel.cutOff;

        for(int k = 0; k < numGridPoints; k++){
            // backward time from this tree's most recent sampling date
            double backwardTime = k*intervalWidth - (mostRecentDate - mostRecentSamplingDate);

            // backwardTime being negative means that the grid point is more recent than the tree's
            // most recent sampling date, in which case lineageCounts should be set to 0
            if(backwardTime < 0){
                lineageCounts[k] = 0;
            }else{
                lineageCounts[k] = countLineagesAtTime(treeModel, backwardTime);
            }
        }
        return lineageCounts;
    }
    */

    private int[] computeLineageCounts(TreeModel treeModel, double mostRecentSamplingDate){
        int[] lineageCounts = new int[numGridPoints];
        double mostRecentDate = Math.max(mostRecentSamplingDateOne, mostRecentSamplingDateTwo);
        double offset = mostRecentDate - mostRecentSamplingDate;

        int nodeCount = treeModel.getNodeCount();
        double[] starts = new double[nodeCount - 1];
        double[] ends   = new double[nodeCount - 1];
        int m = 0;
        for (int i = 0; i < nodeCount; i++){
            NodeRef node = treeModel.getNode(i);
            if (!treeModel.isRoot(node)){
                double h  = treeModel.getNodeHeight(node);
                double ph = treeModel.getNodeHeight(treeModel.getParent(node));
                if (ph > h) {
                    starts[m] = h;
                    ends[m]   = ph;
                    m++;
                }
            }
        }
        java.util.Arrays.sort(starts, 0, m);
        java.util.Arrays.sort(ends, 0, m);

        int si = 0, ei = 0;
        for (int k = 0; k < numGridPoints; k++){
            double backwardTime = k*intervalWidth - offset;
            if (backwardTime < 0){ lineageCounts[k] = 0; continue; }
            while (si < m && starts[si] <= backwardTime) si++;
            while (ei < m && ends[ei]   <= backwardTime) ei++;
            lineageCounts[k] = si - ei;
        }

        if (VERIFY_LINEAGE_COUNTS) {
            for (int k = 0; k < numGridPoints; k++) {
                double bt = k*intervalWidth - offset;
                int expected = (bt < 0) ? 0 : countLineagesAtTime(treeModel, bt);
                if (expected != lineageCounts[k]) {
                    throw new RuntimeException("lineage count mismatch at grid point " + k
                            + ": sweep=" + lineageCounts[k] + " loop=" + expected
                            + " backwardTime=" + bt);
                }
            }
        }

        return lineageCounts;
    }

    // Count the number of lineages in a tree at the given backard time
    // check if there is a more efficient way to do this
    private int countLineagesAtTime(TreeModel treeModel, double backwardTime){
        int count = 0;
        for (int i = 0; i < treeModel.getNodeCount(); i++){
            NodeRef node = treeModel.getNode(i);
            if(!treeModel.isRoot(node)){
                double nodeHeight = treeModel.getNodeHeight(node);
                double parentHeight = treeModel.getNodeHeight(treeModel.getParent(node));
                if(backwardTime >= nodeHeight && backwardTime < parentHeight){
                    count++;
                }
            }
        }
        return count;
    }

    public double getLogLikelihood() {
        if (!twoPathogenModel.isForcingValid()) {
            return Double.NEGATIVE_INFINITY;
        }
        // return -infinity if lineage count constraint is violated
        if (simulator.isLineageConstraintViolated()){
            return Double.NEGATIVE_INFINITY;
        }
        // otherwise, always return 0.0 since trajectory prior and proposal cancel in MH ratio
        return 0.0;
    }

    public void makeDirty(){
        // do nothing
    }

    /*
    protected void handleModelChangedEvent(Model model, Object object, int index){
        if(model == treeModelOne || model == treeModelTwo){
            updateLineageCounts();
        }
        fireModelChanged();
    }
    */

    protected void handleModelChangedEvent(Model model, Object object, int index){
        if(model == treeModelOne){
            lineageCounts[0] = computeLineageCounts(treeModelOne, mostRecentSamplingDateOne);
            simulator.setLineageCounts(lineageCounts);
        } else if(model == treeModelTwo){
            lineageCounts[1] = computeLineageCounts(treeModelTwo, mostRecentSamplingDateTwo);
            simulator.setLineageCounts(lineageCounts);
        }
        fireModelChanged();
    }

    @Override
    protected void handleVariableChangedEvent(Variable variable, int index, Variable.ChangeType type) {
        fireModelChanged();
    }

    protected void storeState(){
        // do nothing
    }

    protected void restoreState(){
        simulator.resetLineageConstraintViolated();
    }

    protected void acceptState(){
        // do nothing
    }

    public Model getModel(){
        return this;
    }

}
