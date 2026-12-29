/*
 * TreeDataLikelihoodParser.java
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

package dr.evomodelxml.treedatalikelihood;

import dr.evolution.alignment.PatternList;
import dr.evolution.alignment.Patterns;
import dr.evolution.tree.Tree;
import dr.evomodel.branchmodel.BranchModel;
import dr.evomodel.branchmodel.HomogeneousBranchModel;
import dr.evomodel.branchmodel.RewardsAwareBranchModel;
import dr.evomodel.branchratemodel.BranchRateModel;
import dr.evomodel.siteratemodel.DiscretizedSiteRateModel;
import dr.evomodel.siteratemodel.GammaSiteRateModel;
import dr.evomodel.siteratemodel.SiteRateModel;
import dr.evomodel.substmodel.BaseSubstitutionModel;
import dr.evomodel.substmodel.FrequencyModel;
import dr.evomodel.substmodel.SubstitutionModel;
import dr.evomodel.tipstatesmodel.TipStatesModel;
import dr.evomodel.treedatalikelihood.*;
import dr.evomodel.treedatalikelihood.DiscreteDataLikelihoodDelegate;
import dr.evomodel.treedatalikelihood.discrete.discretetreedataLikelihood.representations.PostOrderRepresentation;
import dr.evomodel.treedatalikelihood.discrete.discretetreedataLikelihood.representations.RewardsAwarePartialsRepresentation;
import dr.evomodel.treedatalikelihood.discrete.discretetreedataLikelihood.representations.SpectralRotatedPartialsRepresentation;
import dr.evomodel.treedatalikelihood.discrete.discretetreedataLikelihood.representations.SpectralStandardPartialsRepresentation;
import dr.evomodel.treedatalikelihood.preorder.AbstractRealizedDiscreteTraitDelegate;
import dr.evomodel.treelikelihood.PartialsRescalingScheme;
import dr.evomodelxml.treedatalikelihood.markovjumps.MarkovJumpsParserUtils;
import dr.evolution.tree.TreeTraitProvider;
import dr.inference.model.CompoundLikelihood;
import dr.inference.model.Likelihood;
import dr.inference.model.Parameter;
import dr.xml.*;

import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.logging.Logger;

/**
 * @author Andrew Rambaut
 * @author Marc Suchard
 */
public class TreeDataLikelihoodParser extends AbstractXMLObjectParser {

    public static final String BEAGLE_INSTANCE_COUNT = "beagle.instance.count";
    public static final String BEAGLE_THREAD_COUNT = "beagle.thread.count";
    public static final String THREAD_COUNT = "thread.count";

    public static final String TREE_DATA_LIKELIHOOD = "treeDataLikelihood";
    public static final String USE_AMBIGUITIES = "useAmbiguities";
    public static final String INSTANCE_COUNT = "instanceCount";
    public static final String PREFER_GPU = "preferGPU";
    public static final String SCALING_SCHEME = "scalingScheme";
    public static final String DELAY_SCALING = "delayScaling";
    public static final String USE_PREORDER = "usePreOrder";
    public static final String USE_SPECTRAL_REPRESENTATION = "useSpectralRepresentation";

    // Ancestral state reconstruction / Markov jumps, matching the vocabulary of ancestralTreeLikelihood,
    // markovJumpsTreeLikelihood and structuredCoalescent.
    public static final String RECONSTRUCTION_TAG_NAME = "stateTagName";
    public static final String RECONSTRUCTION_TAG = "states";
    public static final String MAP_RECONSTRUCTION = "useMAP";
    public static final String COUNTS = "counts";
    public static final String REWARDS = "rewards";
    public static final String BRANCHRATE_DERIVATIVE = "branchRateDerivative";
    public static final String BRANCHINFINITESIMAL_DERIVATIVE = "branchInfinitesimalDerivative";
    public static final String INITIAL_NUM_CATS = "initialNumCats";
    public static final String PARTITION = "partition";
    public static final String PHYLOGEOFAST = "phyloGeoFast";
    public static final String PHYLOGEOFAST_REPRESENTATION = "phyloGeoFastRepresentation";
    public static final String PHYLOGEOFAST_REPRESENTATION_STANDARD = "spectralStandard";
    public static final String PHYLOGEOFAST_REPRESENTATION_ROTATED = "spectralRotated";

    public String getParserName() {
        return TREE_DATA_LIKELIHOOD;
    }

    protected Likelihood createTreeDataLikelihood(String id,
                                                  int beagleInstanceCount,
                                                  List<PatternList> patternLists,
                                                  List<BranchModel> branchModels,
                                                  List<SiteRateModel> siteRateModels,
                                                  Tree treeModel,
                                                  BranchRateModel branchRateModel,
                                                  TipStatesModel tipStatesModel,
                                                  boolean useAmbiguities,
                                                  boolean preferGPU,
                                                  PartialsRescalingScheme scalingScheme,
                                                  boolean delayRescalingUntilUnderflow,
                                                  PreOrderSettings settings,
                                                  boolean phyloGeoFast,
                                                  String phyloGeoFastRepresentation/*,
                                                  Parameter siteAssignInd,
                                                  List<Parameter> polyaPartitionCategories,
                                                  List<SiteRateModel> polyaSiteRateModels,
                                                  List<BranchModel> polyaBranchModels,
                                                  int initialNumCats*/) throws XMLParseException {

        final Logger logger = Logger.getLogger("dr.evomodel");

        if (tipStatesModel != null) {
            throw new XMLParseException("Tip State Error models are not supported yet with TreeDataLikelihood");
        }

        // Every taxon of a partition must be in the tree. A taxon of the tree that a partition does not have is a
        // ghost in that partition: it has no data there, and nothing is computed for a subtree made only of ghosts.
        boolean hasGhosts = false;
        for (int i = 0; i < patternLists.size(); i++) {
            final PatternList patterns = patternLists.get(i);
            List<String> ghosts = findGhostTaxa(treeModel, patterns);
            if (!ghosts.isEmpty()) {
                hasGhosts = true;
                logGhostTaxa(logger, patterns, ghosts, treeModel.getExternalNodeCount());

                String problem = BeagleDataLikelihoodDelegate.ghostProblem(settings);
                if (phyloGeoFast) {
                    problem = "phyloGeoFast does not support that";
                } else if (branchModels.get(i) instanceof RewardsAwareBranchModel) {
                    problem = "the rewards-aware branch model, " + branchModels.get(i).getId() +
                            ", does not support that";
                }
                if (problem != null) {
                    throw new XMLParseException("The tree, " + treeModel.getId() + ", has " + ghosts.size() +
                            " taxa that are not in the pattern list, " + patterns.getId() + ", but " + problem);
                }

                final String mergeProblem = BeagleDataLikelihoodDelegate.ghostMergeProblem(branchModels.get(i), settings);
                if (mergeProblem != null) {
                    logger.info("  Nodes of the tree with one of them as a child cannot be skipped by joining the " +
                            "branches through them, because " + mergeProblem + "; they are computed from their other " +
                            "child instead, which is exact but slower.");
                }
            }
        }

        boolean useBeagle3MultiPartition = false;

        // the multi-partition delegate has no ghosts
        if (patternLists.size() > 1 && !hasGhosts) {
            // will currently recommend true if using GPU, CUDA or OpenCL.
            useBeagle3MultiPartition = MultiPartitionDataLikelihoodDelegate.IS_MULTI_PARTITION_RECOMMENDED();

            if (System.getProperty("USE_BEAGLE3_EXTENSIONS") != null) {
                useBeagle3MultiPartition = Boolean.parseBoolean(System.getProperty("USE_BEAGLE3_EXTENSIONS"));
            }

            if (System.getProperty("beagle.multipartition.extensions") != null &&
                    !System.getProperty("beagle.multipartition.extensions").equals("auto")) {
                useBeagle3MultiPartition = Boolean.parseBoolean(System.getProperty("beagle.multipartition.extensions"));
            }
        }

        boolean useJava = Boolean.parseBoolean(System.getProperty("java.only", "false"));
        if (useJava) {
            logger.warning("  Java-only computation is not available - ignoring this option.");
        }

        int beagleThreadCount = -1;
        if (System.getProperty(BEAGLE_THREAD_COUNT) != null) {
            // if beagle_thread_count is set then use that - this is a per-instance thread count
            beagleThreadCount = Integer.parseInt(System.getProperty(BEAGLE_THREAD_COUNT));
        }

        if (beagleThreadCount == -1) {
            // no beagle_thread_count is given so use the number of available processors
            // (actually logical threads - so 2 x number of cores when hyperthreads are used).

            beagleThreadCount = Runtime.getRuntime().availableProcessors();
            System.setProperty(BEAGLE_THREAD_COUNT, Integer.toString(beagleThreadCount));

            // 'threadCount' controls the top level number of Java threads holding the
            // likelihood/prior evaluations. Shouldn't be considered here - by default
            // this will use an autosizing thread pool so should probably be left alone.
            // if (System.getProperty(THREAD_COUNT) != null) {
            //  threadCount = Integer.parseInt(System.getProperty(THREAD_COUNT));
            // }
        }

        String plural = (patternLists.size() > 1 ? "s": "");
        if ( useBeagle3MultiPartition) {

            logger.info("\nCreating multi-partition tree data likelihood for " + patternLists.size() + " partition" + plural);

            if ( beagleInstanceCount > 1) {
                logger.warning("  --beagle_instances option is not compatible with BEAGLE multi-partition extensions");
            }

            try {
                DataLikelihoodDelegate dataLikelihoodDelegate = new MultiPartitionDataLikelihoodDelegate(
                        treeModel,
                        patternLists,
                        branchModels,
                        siteRateModels,
                        useAmbiguities,
                        scalingScheme,
                        delayRescalingUntilUnderflow
                );

                return new TreeDataLikelihood(
                        dataLikelihoodDelegate,
                        treeModel,
                        branchRateModel);
            } catch (DataLikelihoodDelegate.DelegateTypeException dte) {
                useBeagle3MultiPartition = false;
            }

        }

        // The multipartition data likelihood isn't available so make a set of single partition data likelihoods
        List<Likelihood> treeDataLikelihoods = new ArrayList<>();

        // Todo: allow for different number of threads per beagle instance according to pattern counts
//        if (beagleThreadCount == -1 && threadCount >= 0) {
//            System.setProperty(BEAGLE_THREAD_COUNT, Integer.toString(threadCount / patternLists.size()));
//        }

        logger.info("\nCreating tree data likelihood" + plural + " for " + patternLists.size() + " partition" + plural);

        if (beagleInstanceCount > 1) {
            logger.info("  dividing each partition between " + beagleInstanceCount + " BEAGLE instances:");
        }

//        if(siteAssignInd == null) {

        for (int i = 0; i < patternLists.size(); i++) {
            PatternList partitionPatterns = patternLists.get(i);
            // can't divide up a partition by more than the number of patterns...
            int bic = Math.min(partitionPatterns.getPatternCount(), beagleInstanceCount);

            for (int j = 0; j < bic; j++) {
                PatternList subPatterns = new Patterns(partitionPatterns, j, bic, partitionPatterns.areUnique());
                DataLikelihoodDelegate dataLikelihoodDelegate;
                if (phyloGeoFast) {
                    final DiscreteDataLikelihoodDelegate.PartialTransform postOrderTransform =
                            DiscreteDataLikelihoodDelegate.PartialTransform.IDENTITY;
                    final DiscreteDataLikelihoodDelegate.PartialTransform preOrderTransform =
                            DiscreteDataLikelihoodDelegate.PartialTransform.IDENTITY;
                    final BranchModel branchModel = branchModels.get(i);
                    final BaseSubstitutionModel substitutionModel = (BaseSubstitutionModel)
                            branchModel.getSubstitutionModels().get(0); //TODO generalize

                    final PostOrderRepresentation postOrderRepresentation;
                    if (PHYLOGEOFAST_REPRESENTATION_ROTATED.equalsIgnoreCase(phyloGeoFastRepresentation)) {
                        postOrderRepresentation = new SpectralRotatedPartialsRepresentation(substitutionModel, treeModel.getNodeCount());
                    } else if (PHYLOGEOFAST_REPRESENTATION_STANDARD.equalsIgnoreCase(phyloGeoFastRepresentation)) {
                        postOrderRepresentation = new SpectralStandardPartialsRepresentation(substitutionModel, treeModel.getNodeCount());
                    } else {
                        throw new XMLParseException("Unknown " + PHYLOGEOFAST_REPRESENTATION + " value '" +
                                phyloGeoFastRepresentation + "'. Expected '" +
                                PHYLOGEOFAST_REPRESENTATION_STANDARD + "' or '" +
                                PHYLOGEOFAST_REPRESENTATION_ROTATED + "'.");
                    }

                    dataLikelihoodDelegate = new DiscreteDataLikelihoodDelegate(
                                treeModel,
                                subPatterns,
                                branchModel,
                                siteRateModels.get(i),
                                useAmbiguities,
                                preferGPU,
                                scalingScheme,
                                delayRescalingUntilUnderflow,
                                settings,
                                postOrderRepresentation,
                                postOrderTransform,
                                preOrderTransform,
                                null,
                                null
                        );

                } else if (branchModels.get(i) instanceof RewardsAwareBranchModel) {

                    final DiscreteDataLikelihoodDelegate.PartialTransform postOrderTransform =
                            DiscreteDataLikelihoodDelegate.PartialTransform.IDENTITY;
                    final DiscreteDataLikelihoodDelegate.PartialTransform preOrderTransform =
                            DiscreteDataLikelihoodDelegate.PartialTransform.IDENTITY;
                    final Parameter siteAssignInd = null;
                    final Parameter partitionCat = null;
                    final BranchModel branchModel = branchModels.get(i);
                    if (!(branchModel instanceof RewardsAwareBranchModel)) {
                        throw new XMLParseException(
                                "DiscreteDataLikelihoodDelegate currently only supports RewardsAwareBranchModel in this parser branch."
                        );
                    }
                    RewardsAwarePartialsRepresentation rewardsAwarePartialsRepresentation =
                            new RewardsAwarePartialsRepresentation((RewardsAwareBranchModel) branchModel);
                    dataLikelihoodDelegate = new DiscreteDataLikelihoodDelegate(
                            treeModel,
                            subPatterns,
                            branchModel,
                            siteRateModels.get(i),
                            useAmbiguities,
                            preferGPU,
                            scalingScheme,
                            delayRescalingUntilUnderflow,
                            settings,
                            rewardsAwarePartialsRepresentation,
                            postOrderTransform,
                            preOrderTransform,
                            siteAssignInd,
                            partitionCat
                    );

                } else {
                    try {
                        dataLikelihoodDelegate = new BeagleDataLikelihoodDelegate(
                                treeModel,
                                subPatterns,
                                branchModels.get(i),
                                siteRateModels.get(i),
                                useAmbiguities,
                                preferGPU,
                                scalingScheme,
                                delayRescalingUntilUnderflow,
                                settings,
                                null,
                                null,
                                true);
                    } catch (NumberFormatException nfe) { // a malformed -Dbeagle.* property, not an XML error
                        throw nfe;
                    } catch (IllegalArgumentException iae) { // e.g., a feature that the native BEAGLE lacks
                        throw new XMLParseException(iae.getMessage());
                    }
                }
                TreeDataLikelihood treeDataLikelihood = new TreeDataLikelihood(
                        dataLikelihoodDelegate,
                        treeModel,
                        branchRateModel);

                treeDataLikelihood.setId(id + "_" + (j + 1));
                treeDataLikelihoods.add(treeDataLikelihood);
            }
        }
//        }else{
//
//            for (int i = 0; i < initialNumCats; i++) {
//
//                DataLikelihoodDelegate dataLikelihoodDelegate = new BeagleDataLikelihoodDelegate(
//                        treeModel,
//                        patternLists.get(0),
//                        polyaBranchModels.get(i),
//                        polyaSiteRateModels.get(i),
//                        useAmbiguities,
//                        preferGPU,
//                        scalingScheme,
//                        delayRescalingUntilUnderflow,
//                        settings,
//                        siteAssignInd,
//                        polyaPartitionCategories.get(i));
//
//                treeDataLikelihoods.add(
//                        new TreeDataLikelihood(
//                                dataLikelihoodDelegate,
//                                treeModel,
//                                branchRateModel));
//
//            }
//
//            for (int i = initialNumCats; i < polyaSiteRateModels.size(); i++) {
//
//                DataLikelihoodDelegate dld = null;
//
//                treeDataLikelihoods.add(
//                        new TreeDataLikelihood(
//                                dld,
//                                treeModel,
//                                branchRateModel));
//
//            }
//
//
//
//        }

        if (treeDataLikelihoods.size() == 1) {
            return treeDataLikelihoods.get(0);
        }

        return new CompoundLikelihood(treeDataLikelihoods);
    }

    public Object parseXMLObject(XMLObject xo) throws XMLParseException {

//        int initialNumCats = xo.getAttribute(INITIAL_NUM_CATS, 3);
        boolean useAmbiguities = xo.getAttribute(USE_AMBIGUITIES, false);
        boolean usePreOrder = xo.getAttribute(USE_PREORDER, false);
        boolean useSpectralRepresentation = xo.getAttribute(USE_SPECTRAL_REPRESENTATION, false);
        boolean branchRateDerivative = xo.getAttribute(BRANCHRATE_DERIVATIVE, usePreOrder);
        boolean branchInfinitesimalDerivative = xo.getAttribute(BRANCHINFINITESIMAL_DERIVATIVE, false);
        boolean useRewardAwareBranchModelDelegate = xo.getAttribute("useRewardAwareBranchModelDelegate", false);
        boolean useAugmentedEpochNodes = xo.getAttribute("useAugmentedEpochNodes", false);
        if (usePreOrder != (branchRateDerivative || branchInfinitesimalDerivative)) {
            throw new RuntimeException("Need to specify derivative types.");
        }
        PreOrderSettings settings = new PreOrderSettings(usePreOrder, branchRateDerivative, branchInfinitesimalDerivative, useAmbiguities,
                useSpectralRepresentation, useRewardAwareBranchModelDelegate, useAugmentedEpochNodes);

        int beagleInstanceCount = xo.getAttribute(INSTANCE_COUNT, 1);
        String bic = System.getProperty(BEAGLE_INSTANCE_COUNT);
        if (bic != null && bic.length() > 0) {
            beagleInstanceCount = Math.max(1, Integer.parseInt(bic));
        }

        List<PatternList> patternLists = new ArrayList<PatternList>();
        List<SiteRateModel> siteRateModels = new ArrayList<SiteRateModel>();
        List<BranchModel> branchModels = new ArrayList<BranchModel>();
        List<BranchModel> polyaBranchModels = new ArrayList<BranchModel>();
        List<Parameter> polyaPartitionCategories = new ArrayList<Parameter>();
        List<SiteRateModel> polyaSiteRateModels = new ArrayList<SiteRateModel>();
        Parameter indicators = null;

        boolean hasSinglePartition = false;

        PatternList patternList = (PatternList)xo.getChild(PatternList.class);
        if (patternList != null) {
            hasSinglePartition = true;
            patternLists.add(patternList);

            SiteRateModel siteRateModel = (SiteRateModel) xo.getChild(SiteRateModel.class);
            if (siteRateModel == null) {
                siteRateModel = new DiscretizedSiteRateModel("SiteRateModel");
            }
            siteRateModels.add(siteRateModel);

            FrequencyModel rootFreqModel = (FrequencyModel) xo.getChild(FrequencyModel.class);

            BranchModel branchModel = (BranchModel) xo.getChild(BranchModel.class);
            if (branchModel == null) {
                SubstitutionModel substitutionModel = (SubstitutionModel) xo.getChild(SubstitutionModel.class);
                if (substitutionModel == null && siteRateModel instanceof GammaSiteRateModel) {
                    // for backwards compatibility the old GammaSiteRateModelParser can provide the substitution model...
                    substitutionModel = ((GammaSiteRateModel)siteRateModel).getSubstitutionModel();
                }
                if (substitutionModel == null) {
                    throw new XMLParseException("No substitution model available for partition in DataTreeLikelihood: "+xo.getId());
                }
                branchModel = new HomogeneousBranchModel(substitutionModel, rootFreqModel);
            }
            branchModels.add(branchModel);
        }

        int k = 0;
        for (int i = 0; i < xo.getChildCount(); i++) {
            if (xo.getChildName(i).equals(PARTITION)) {
                if (hasSinglePartition) {
                    throw new XMLParseException("Either a single set of patterns should be given or multiple 'partitions' elements within DataTreeLikelihood: "+xo.getId());
                }
                k += 1;

                XMLObject cxo = (XMLObject)xo.getChild(i);

//                int numSiteModelsInPartition = 0;
//
//                for(int j = 0; j < cxo.getChildCount(); j++) {
//                    Object testObject = cxo.getChild(j);
//
//                    if(testObject instanceof GammaSiteRateModel){
//                        GammaSiteRateModel polyaSiteRateModel = (GammaSiteRateModel) testObject;
//                        polyaSiteRateModels.add(polyaSiteRateModel);
//                        Parameter category = new Parameter.Default(1);
//                        category.setParameterValue(0,numSiteModelsInPartition);
//                        polyaPartitionCategories.add(category);
//                        BranchModel polyaBranchModel = new HomogeneousBranchModel(polyaSiteRateModel.getSubstitutionModel(), null);
//                        polyaBranchModels.add(polyaBranchModel);
//                        numSiteModelsInPartition += 1;
//                    }
//                }

                patternList = (PatternList) cxo.getChild(PatternList.class);
                patternLists.add(patternList);

                indicators = (Parameter) cxo.getChild(Parameter.class);

                SiteRateModel siteRateModel = (SiteRateModel) cxo.getChild(SiteRateModel.class);
                if (siteRateModel == null) {
                    siteRateModel = new DiscretizedSiteRateModel("SiteRateModel");
                }
                siteRateModels.add(siteRateModel);

                FrequencyModel rootFreqModel = (FrequencyModel) xo.getChild(FrequencyModel.class);

                BranchModel branchModel = (BranchModel) cxo.getChild(BranchModel.class);
                if (branchModel == null) {
                    SubstitutionModel substitutionModel = (SubstitutionModel) cxo.getChild(SubstitutionModel.class);
                    if (substitutionModel == null && siteRateModel instanceof DiscretizedSiteRateModel) {
                        // for backwards compatibility the old GammaSiteRateModelParser can provide the substitution model...
                        substitutionModel = ((DiscretizedSiteRateModel)siteRateModel).getSubstitutionModel();
                    }
                    if (substitutionModel == null && siteRateModel instanceof GammaSiteRateModel) {
                        // for backwards compatibility the old GammaSiteRateModelParser can provide the substitution model...
                        substitutionModel = ((GammaSiteRateModel)siteRateModel).getSubstitutionModel();
                    }
                    if (substitutionModel == null) {
                        throw new XMLParseException("No substitution model available for partition " + k + " in DataTreeLikelihood: "+xo.getId());
                    }
                    branchModel = new HomogeneousBranchModel(substitutionModel, rootFreqModel);
                }
                branchModels.add(branchModel);

                BranchRateModel branchRateModel = (BranchRateModel) cxo.getChild(BranchRateModel.class);
                if (branchRateModel != null) {
                    throw new XMLParseException("Partitions are not currently allowed their own BranchRateModel in TreeDataLikelihood object '"+xo.getId());
                }
            }
        }

        if (patternLists.size() == 0) {
            throw new XMLParseException("Either a single set of patterns should be given or multiple 'partitions' elements within DataTreeLikelihood: "+xo.getId());
        }

        Tree treeModel = (Tree) xo.getChild(Tree.class);

        BranchRateModel branchRateModel = (BranchRateModel) xo.getChild(BranchRateModel.class);
        if (branchRateModel == null) {
            throw new XMLParseException("BranchRateModel missing from TreeDataLikelihood object '"+xo.getId());
            // branchRateModel = new DefaultBranchRateModel();
        }

        TipStatesModel tipStatesModel = (TipStatesModel) xo.getChild(TipStatesModel.class);

        final boolean preferGPU = xo.getAttribute(PREFER_GPU, false);

        PartialsRescalingScheme scalingScheme = PartialsRescalingScheme.DEFAULT;
        if (xo.hasAttribute(SCALING_SCHEME)) {
            scalingScheme = PartialsRescalingScheme.parseFromString(xo.getStringAttribute(SCALING_SCHEME));
            if (scalingScheme == null)
                throw new XMLParseException("Unknown scaling scheme '"+xo.getStringAttribute(SCALING_SCHEME)+"' in "+
                        "TreeDataLikelihood object '"+xo.getId());

        }

        final boolean delayScaling = xo.getAttribute(DELAY_SCALING, true);
        final boolean phyloGeoFast = xo.getAttribute(PHYLOGEOFAST, false);
        final String phyloGeoFastRepresentation = xo.getAttribute(
                PHYLOGEOFAST_REPRESENTATION,
                PHYLOGEOFAST_REPRESENTATION_STANDARD);

        if (tipStatesModel != null) {
            throw new XMLParseException("TreeDataLikelihood is not currently compatible with TipStateModel (i.e., a sequence error model).");
        }

        Likelihood treeDataLikelihood = createTreeDataLikelihood(
                xo.getId(),
                beagleInstanceCount,
                patternLists,
                branchModels,
                siteRateModels,
                treeModel,
                branchRateModel,
                null,
                useAmbiguities,
                preferGPU,
                scalingScheme,
                delayScaling,
                settings,
                phyloGeoFast,
                phyloGeoFastRepresentation/*,
                indicators,
                polyaPartitionCategories,
                polyaSiteRateModels,
                polyaBranchModels,
                initialNumCats*/);

        parseReconstruction(xo, treeDataLikelihood);

        return treeDataLikelihood;
    }

    //************************************************************************
    // AbstractXMLObjectParser implementation
    //************************************************************************

    public String getParserDescription() {
        return "This element represents the likelihood of data on a tree given the site model.";
    }

    public Class getReturnType() {
        return Likelihood.class;
    }

    /**
     * @return the ids of the taxa of the tree that are not in the pattern list, in the order of the tree's tips
     * @throws XMLParseException if the pattern list has a taxon that the tree does not, or none that it does
     */
    public static List<String> findGhostTaxa(Tree tree, PatternList patterns) throws XMLParseException {
        Set<String> treeIds = new HashSet<String>();
        for (int i = 0; i < tree.getExternalNodeCount(); i++) {
            treeIds.add(tree.getTaxonId(i));
        }

        Set<String> patternIds = new HashSet<String>();
        for (int i = 0; i < patterns.getTaxonCount(); i++) {
            String id = patterns.getTaxonId(i);
            if (!treeIds.contains(id)) {
                throw new XMLParseException("The pattern list, " + patterns.getId() + ", has a taxon, " + id +
                        ", that is not in the tree, " + tree.getId());
            }
            patternIds.add(id);
        }

        List<String> ghosts = new ArrayList<String>();
        for (int i = 0; i < tree.getExternalNodeCount(); i++) {
            if (!patternIds.contains(tree.getTaxonId(i))) {
                ghosts.add(tree.getTaxonId(i));
            }
        }

        if (ghosts.size() == tree.getExternalNodeCount()) {
            throw new XMLParseException("The pattern list, " + patterns.getId() + ", has none of the taxa in the " +
                    "tree, " + tree.getId());
        }
        return ghosts;
    }

    /**
     * Says which taxa a partition has no sequences for, since a taxon left out of an alignment by mistake is not an
     * error.
     */
    public static void logGhostTaxa(Logger logger, PatternList patterns, List<String> ghosts, int taxonCount) {
        final int shown = 20;
        StringBuilder sb = new StringBuilder("  ");
        sb.append(ghosts.size()).append(" of the ").append(taxonCount).append(" taxa in the tree are not in ")
                .append(patterns.getId() != null ? patterns.getId() : "a partition")
                .append(" and have no data in it: ");
        for (int i = 0; i < Math.min(shown, ghosts.size()); i++) {
            sb.append(i > 0 ? ", " : "").append(ghosts.get(i));
        }
        if (ghosts.size() > shown) {
            sb.append(" and ").append(ghosts.size() - shown).append(" more");
        }
        logger.info(sb.toString());
    }

    /** Every PatternList the XML supplied, whether written flat or inside &lt;partition&gt; elements. */
    private static List<PatternList> collectPatternLists(XMLObject xo) {
        List<PatternList> found = new ArrayList<PatternList>();
        for (int i = 0; i < xo.getChildCount(); i++) {
            Object child = xo.getChild(i);
            if (child instanceof PatternList) {
                found.add((PatternList) child);
            } else if (child instanceof XMLObject && ((XMLObject) child).getName().equals(PARTITION)) {
                XMLObject partition = (XMLObject) child;
                for (int j = 0; j < partition.getChildCount(); j++) {
                    if (partition.getChild(j) instanceof PatternList) {
                        found.add((PatternList) partition.getChild(j));
                    }
                }
            }
        }
        return found;
    }

    /**
     * Wire ancestral state reconstruction, and optionally Markov jumps, onto a TreeDataLikelihood.
     * Does nothing unless the XML asks for it, so an ordinary treeDataLikelihood pays nothing.
     * Mirrors what StructuredCoalescentLikelihoodParser does for BASTA.
     */
    private static void parseReconstruction(XMLObject xo, Likelihood likelihood) throws XMLParseException {

        final boolean wantsStates = xo.hasAttribute(RECONSTRUCTION_TAG_NAME);
        final boolean wantsJumps = xo.hasChildNamed(COUNTS) || xo.hasChildNamed(REWARDS);

        if (!wantsStates && !wantsJumps) {
            return;
        }

        if (!(likelihood instanceof TreeDataLikelihood)) {
            throw new XMLParseException("Ancestral state reconstruction needs a single tree data likelihood; " +
                    "this one was split into several (check instanceCount and the number of partitions).");
        }

        TreeDataLikelihood treeDataLikelihood = (TreeDataLikelihood) likelihood;
        DataLikelihoodDelegate delegate = treeDataLikelihood.getDataLikelihoodDelegate();

        if (!(delegate instanceof BeagleDataLikelihoodDelegate)) {
            throw new XMLParseException("Ancestral state reconstruction is only implemented for the BEAGLE " +
                    "likelihood delegate, not " + delegate.getClass().getSimpleName() + ".");
        }

        BeagleDataLikelihoodDelegate beagleDelegate = (BeagleDataLikelihoodDelegate) delegate;

        // Ask the pattern list the XML supplied, not the delegate's internal copy: Patterns built by the
        // subsetting constructor report areUnique() == true whatever they were built from (the field is
        // only assigned by the single-argument addPatterns overloads).
        for (PatternList supplied : collectPatternLists(xo)) {
            if (supplied.areUnique()) {
                throw new XMLParseException("Ancestral state reconstruction cannot be used with compressed (unique) patterns.");
            }
        }

        // Ghost taxa make BEAGLE skip branches and splice their parents' branches together, so a branch of
        // the BEAST tree need not have a transition matrix at all (beagleGetTransitionMatrix then returns
        // BEAGLE_ERROR_OUT_OF_RANGE). usePreOrder already refuses ghosts; reconstruction must too.
        for (PatternList supplied : collectPatternLists(xo)) {
            List<String> ghosts = findGhostTaxa(treeDataLikelihood.getTree(), supplied);
            if (!ghosts.isEmpty()) {
                throw new XMLParseException("Ancestral state reconstruction cannot be used when the tree has taxa " +
                        "that are absent from the pattern list (" + ghosts.size() + " such taxa in " +
                        (supplied.getId() != null ? supplied.getId() : "a partition") + ").");
            }
        }

        // With augmented epoch nodes BEAGLE's tree carries extra degree-2 nodes that the BEAST tree does
        // not, so a branch's matrix buffer no longer corresponds to the branch ProcessSimulation walks.
        // That would give silently wrong matrices rather than an error, so refuse it outright.
        if (beagleDelegate.getEvolutionaryProcessDelegate() instanceof EpochEvolutionaryProcessDelegate) {
            throw new XMLParseException("Ancestral state reconstruction is not implemented for epoch models " +
                    "with augmented nodes (useAugmentedEpochNodes=\"true\").");
        }

        final String tag = xo.getAttribute(RECONSTRUCTION_TAG_NAME, RECONSTRUCTION_TAG);
        final boolean useMAP = xo.getAttribute(MAP_RECONSTRUCTION, false);

        AbstractRealizedDiscreteTraitDelegate traitDelegate = new AbstractRealizedDiscreteTraitDelegate.Fit(
                tag + AbstractRealizedDiscreteTraitDelegate.NAME_SUFFIX,
                treeDataLikelihood, beagleDelegate, useMAP);

        TreeTraitProvider simulation = new ProcessSimulation(treeDataLikelihood, traitDelegate);
        treeDataLikelihood.addTraits(simulation.getTreeTraits());

        if (wantsJumps) {
            // CompleteHistoryAddOn samples every branch under getSubstitutionModels().get(0), so a
            // non-homogeneous branch model would be silently wrong rather than throw.
            if (beagleDelegate.getEvolutionaryProcessDelegate().getSubstitutionModelCount() > 1) {
                throw new XMLParseException("Markov jumps are only implemented for a homogeneous branch model; " +
                        "this one has " + beagleDelegate.getEvolutionaryProcessDelegate().getSubstitutionModelCount() +
                        " substitution models.");
            }
            MarkovJumpsParserUtils.parseXMLObject(xo, treeDataLikelihood.getTree(),
                    beagleDelegate, traitDelegate, tag);
        }
    }

    public static final XMLSyntaxRule[] rules = {
            AttributeRule.newBooleanRule(USE_AMBIGUITIES, true),
            AttributeRule.newBooleanRule(PREFER_GPU, true),
            AttributeRule.newStringRule(SCALING_SCHEME,true),
            AttributeRule.newIntegerRule(INSTANCE_COUNT, true),
            AttributeRule.newBooleanRule(PHYLOGEOFAST, true),
            AttributeRule.newStringRule(PHYLOGEOFAST_REPRESENTATION, true),
            AttributeRule.newStringRule(RECONSTRUCTION_TAG_NAME, true,
                    "Reconstruct ancestral states and publish them under this trait name"),
            AttributeRule.newBooleanRule(MAP_RECONSTRUCTION, true,
                    "Take the conditional mode at each node instead of drawing from the conditional distribution"),

            // really it should be this set of elements or the PARTITION elements
            new OrRule(
                    new AndRule(new XMLSyntaxRule[]{
                            new ElementRule(PatternList.class, true),
                            new ElementRule(SubstitutionModel.class, true),
                            new ElementRule(SiteRateModel.class, true),
                            new ElementRule(FrequencyModel.class, true),
                            new ElementRule(BranchModel.class, true)}
                    ),
                    new ElementRule(PARTITION, new XMLSyntaxRule[] {
                            new ElementRule(PatternList.class),
                            new ElementRule(SubstitutionModel.class, true),
                            //new ElementRule(SiteRateModel.class),
                            new ElementRule(SiteRateModel.class, 1, Integer.MAX_VALUE),
                            new ElementRule(FrequencyModel.class, true),
                            new ElementRule(BranchModel.class, true),
                            new ElementRule(Parameter.class, true),
                    }, 1, Integer.MAX_VALUE)),

            new ElementRule(BranchRateModel.class, true),
            new ElementRule(Tree.class),
            new ElementRule(TipStatesModel.class, true),

            new ElementRule(COUNTS, new XMLSyntaxRule[]{
                    new ElementRule(Parameter.class, 1, Integer.MAX_VALUE)}, true),
            new ElementRule(REWARDS, new XMLSyntaxRule[]{
                    new ElementRule(Parameter.class, 1, Integer.MAX_VALUE)}, true)
    };

    public XMLSyntaxRule[] getSyntaxRules() {
        return rules;
    }
}
