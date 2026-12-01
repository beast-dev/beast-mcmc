/*
 * MultiTypeBirthDeathGradient.java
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

import dr.evolution.tree.Tree;
import dr.evomodel.tree.TreeModel;
import dr.evomodel.treedatalikelihood.discrete.NodeHeightProxyParameter;
import dr.inference.distribution.GeneralizedLinearModel;
import dr.inference.hmc.GradientWrtParameterProvider;
import dr.inference.model.CompoundLikelihood;
import dr.inference.model.CompoundParameter;
import dr.inference.model.DuplicatedParameter;
import dr.inference.model.Likelihood;
import dr.inference.model.Parameter;
import dr.inference.model.ProductParameter;
import dr.xml.Reportable;

import java.util.Collections;
import java.util.List;
import java.util.function.Function;

/**
 * @author Yucai Shao
 */
public class MultiTypeBirthDeathGradient implements GradientWrtParameterProvider, Reportable {

    private final WrtParameter role;
    private final MultiTypeBirthDeathSerialSamplingModel model;
    private final List<Tree> trees;
    private final Likelihood likelihood;
    private final Parameter parameter;
    private final boolean glmEffects;

    public MultiTypeBirthDeathGradient(WrtParameter role, List<Likelihood> likelihoods) {
        List<SpeciationLikelihood> leaves = MultiTypeBirthDeathSerialSamplingModel.speciationLikelihoods(likelihoods);
        this.role = role;
        this.model = (MultiTypeBirthDeathSerialSamplingModel) leaves.get(0).getSpeciationModel();
        this.trees = Collections.unmodifiableList(MultiTypeBirthDeathSerialSamplingModel.treesOf(leaves));
        this.likelihood = likelihoods.size() == 1 ? likelihoods.get(0) : new CompoundLikelihood(likelihoods);
        this.parameter = role.getParameter(model, trees);
        if (role != WrtParameter.NODE_HEIGHT) checkMovable(parameter);
        this.glmEffects = (role == WrtParameter.MIGRATION_RATE && model.getMigrationGlm() != null)
                || (role == WrtParameter.R0_AMONG_TYPES && model.getR0AmongTypesGlm() != null);
    }

    public int getTreeCount() { return trees.size(); }

    @Override
    public Likelihood getLikelihood() { return likelihood; }

    @Override
    public Parameter getParameter() { return parameter; }

    @Override
    public int getDimension() { return parameter.getDimension(); }

    @Override
    public double[] getGradientLogDensity() {
        return role.gradient(model, trees, parameter);
    }

    @Override
    public String getReport() {
        double lower = glmEffects ? Double.NEGATIVE_INFINITY : 0.0;
        double upper = role == WrtParameter.S ? 1.0 : Double.POSITIVE_INFINITY;
        return GradientWrtParameterProvider.getReportAndCheckForError(this, lower, upper, 1e-3);
    }

    private void checkMovable(Parameter p) {
        if (p instanceof CompoundParameter) {
            CompoundParameter compound = (CompoundParameter) p;
            for (int i = 0; i < compound.getParameterCount(); i++) checkMovable(compound.getParameter(i));
            return;
        }
        if (p instanceof DuplicatedParameter || p instanceof ProductParameter || p instanceof Parameter.Proxy) {
            String id = p.getId() != null ? p.getId() : p.getParameterName();
            String type = p.getClass().getSimpleName();
            if (type.isEmpty()) type = p.getClass().getName();
            throw new IllegalArgumentException("the <" + role.getName() + "> parameter " + id + " is a " + type
                    + ", which HMC cannot move; give the model a plain <parameter> (a shared rate can have "
                    + "dimension 1)");
        }
    }

    private static final int NO_BLOCK = -1, BIRTH = 0, DEATH = 1, SAMPLING = 2, BIRTH_AMONG_TYPES = 3, MIGRATION = 4;

    public enum WrtParameter {
        BIRTH_RATE("birthRate", MultiTypeBirthDeathSerialSamplingModel::getBirthRateParameter, BIRTH),
        DEATH_RATE("deathRate", MultiTypeBirthDeathSerialSamplingModel::getDeathRateParameter, DEATH),
        SAMPLING_RATE("samplingRate", MultiTypeBirthDeathSerialSamplingModel::getSamplingRateParameter, SAMPLING),
        BIRTH_RATE_AMONG_TYPES("birthRateAmongTypes",
                MultiTypeBirthDeathSerialSamplingModel::getBirthRateAmongTypesParameter, BIRTH_AMONG_TYPES),
        MIGRATION_RATE("migrationRate", MultiTypeBirthDeathSerialSamplingModel::getMigrationRateParameter,
                MIGRATION) {
            @Override
            Parameter getParameter(MultiTypeBirthDeathSerialSamplingModel model, List<Tree> trees) {
                if (model.getMigrationGlm() != null) return fixedEffects(model.getMigrationGlm());
                return given(model);
            }

            @Override
            double[] gradient(MultiTypeBirthDeathSerialSamplingModel model, List<Tree> trees, Parameter parameter) {
                if (!model.isEpidemiological()) return super.gradient(model, trees, parameter);
                return model.pullBackMigration(model.getNaturalGradient(trees));
            }
        },
        R0("R0") {
            @Override
            Parameter getParameter(MultiTypeBirthDeathSerialSamplingModel model, List<Tree> trees) {
                epidemiologicalChild(model, this);
                return model.getR0Parameter();
            }

            @Override
            double[] gradient(MultiTypeBirthDeathSerialSamplingModel model, List<Tree> trees, Parameter parameter) {
                return model.pullBackR0(model.getNaturalGradient(trees));
            }
        },
        D("D") {
            @Override
            Parameter getParameter(MultiTypeBirthDeathSerialSamplingModel model, List<Tree> trees) {
                epidemiologicalChild(model, this);
                return model.getDParameter();
            }

            @Override
            double[] gradient(MultiTypeBirthDeathSerialSamplingModel model, List<Tree> trees, Parameter parameter) {
                return model.pullBackD(model.getNaturalGradient(trees));
            }
        },
        S("S") {
            @Override
            Parameter getParameter(MultiTypeBirthDeathSerialSamplingModel model, List<Tree> trees) {
                epidemiologicalChild(model, this);
                return model.getSParameter();
            }

            @Override
            double[] gradient(MultiTypeBirthDeathSerialSamplingModel model, List<Tree> trees, Parameter parameter) {
                return model.pullBackS(model.getNaturalGradient(trees));
            }
        },
        R0_AMONG_TYPES("R0AmongTypes") {
            @Override
            Parameter getParameter(MultiTypeBirthDeathSerialSamplingModel model, List<Tree> trees) {
                epidemiologicalChild(model, this);
                GeneralizedLinearModel glm = model.getR0AmongTypesGlm();
                if (glm != null) return fixedEffects(glm);
                Parameter cross = model.getR0AmongTypesParameter();
                if (cross == null) throw missing(model, this);
                return cross;
            }

            @Override
            double[] gradient(MultiTypeBirthDeathSerialSamplingModel model, List<Tree> trees, Parameter parameter) {
                return model.pullBackR0AmongTypes(model.getNaturalGradient(trees));
            }
        },
        ORIGIN("origin") {
            @Override
            Parameter getParameter(MultiTypeBirthDeathSerialSamplingModel model, List<Tree> trees) {
                Parameter origin = model.getOriginParameter();
                if (origin == null) throw missing(model, this);
                return origin;
            }

            @Override
            double[] gradient(MultiTypeBirthDeathSerialSamplingModel model, List<Tree> trees, Parameter parameter) {
                return new double[]{model.getOriginGradient(trees)};
            }
        },
        NODE_HEIGHT("nodeHeight") {
            @Override
            Parameter getParameter(MultiTypeBirthDeathSerialSamplingModel model, List<Tree> trees) {
                if (trees.size() != 1) {
                    throw new IllegalArgumentException(getName() + " takes exactly one <speciationLikelihood>, and "
                            + "these likelihoods hold " + trees.size() + " trees");
                }
                Tree tree = trees.get(0);
                if (!(tree instanceof TreeModel)) {
                    throw new IllegalArgumentException(getName() + " needs a <treeModel>: the tree " + tree.getId()
                            + " is not one");
                }
                if (model.isClusterForm() || model.hasIntroductionProfile()) {
                    throw new IllegalArgumentException("a gradient with respect to node heights is not available for "
                            + MultiTypeBirthDeathSerialSamplingModel.CLUSTER_FORM + " or with an <"
                            + MultiTypeBirthDeathSerialSamplingModel.INTRODUCTION_PROFILE + ">: their root terms move "
                            + "with the root age");
                }
                return new NodeHeightProxyParameter("mtbd.nodeHeights", (TreeModel) tree, true);
            }

            @Override
            double[] gradient(MultiTypeBirthDeathSerialSamplingModel model, List<Tree> trees, Parameter parameter) {
                Tree tree = trees.get(0);
                double[] ages = model.getNodeHeightGradient(tree);
                int tips = tree.getExternalNodeCount();
                double[] out = new double[parameter.getDimension()];
                for (int k = 0; k < out.length; k++) out[k] = ages[k + tips];
                return out;
            }
        };

        private final String name;
        private final Function<MultiTypeBirthDeathSerialSamplingModel, Parameter> child;
        private final int rateBlock;

        WrtParameter(String name) {
            this(name, null, NO_BLOCK);
        }

        WrtParameter(String name, Function<MultiTypeBirthDeathSerialSamplingModel, Parameter> child, int rateBlock) {
            this.name = name;
            this.child = child;
            this.rateBlock = rateBlock;
        }

        public String getName() { return name; }

        Parameter getParameter(MultiTypeBirthDeathSerialSamplingModel model, List<Tree> trees) {
            directChild(model, this);
            return given(model);
        }

        Parameter given(MultiTypeBirthDeathSerialSamplingModel model) {
            Parameter p = child.apply(model);
            if (p == null) throw missing(model, this);
            return p;
        }

        double[] gradient(MultiTypeBirthDeathSerialSamplingModel model, List<Tree> trees, Parameter parameter) {
            double[] natural = model.getNaturalGradient(trees);
            int dim = parameter.getDimension();
            boolean pair = rateBlock == BIRTH_AMONG_TYPES || rateBlock == MIGRATION;
            return pair ? perPair(model, natural, dim, rateBlock) : perType(model, natural, dim, rateBlock);
        }

        private static final String[] NO_GRADIENT = {"treatmentProbability", "samplingProbability", "rootFrequencies",
                "typeFrequencies"};

        public static WrtParameter factory(String name) {
            String several = "give one role per <multiTypeBirthDeathGradient> and put several in a <compoundGradient>";
            if (name.contains(",")) {
                throw new IllegalArgumentException("wrtParameter=\"" + name + "\" lists several roles: " + several);
            }
            if (name.equals("all")) {
                throw new IllegalArgumentException("wrtParameter=\"all\" is not supported: " + several);
            }
            for (String fixed : NO_GRADIENT) {
                if (fixed.equals(name)) {
                    throw new IllegalArgumentException("wrtParameter=\"" + name + "\" has no gradient: leave it fixed "
                            + "or move it with a Metropolis-Hastings operator");
                }
            }
            for (WrtParameter role : values()) {
                if (role.name.equals(name)) return role;
            }
            throw new IllegalArgumentException("unknown wrtParameter \"" + name + "\"; expected one of birthRate, "
                    + "deathRate, samplingRate, birthRateAmongTypes, migrationRate, R0, D, S, R0AmongTypes, origin, "
                    + "nodeHeight");
        }
    }

    private static int naturalIndex(MultiTypeBirthDeathSerialSamplingModel model, int block, int epoch, int i, int j) {
        int k = model.getTypeCount();
        boolean cladogenetic = model.isCladogenetic();
        switch (block) {
            case BIRTH:
                return MultiTypeBirthDeathSerialSamplingModel.birthIndex(k, cladogenetic, epoch, i);
            case DEATH:
                return MultiTypeBirthDeathSerialSamplingModel.deathIndex(k, cladogenetic, epoch, i);
            case SAMPLING:
                return MultiTypeBirthDeathSerialSamplingModel.samplingIndex(k, cladogenetic, epoch, i);
            case BIRTH_AMONG_TYPES:
                return MultiTypeBirthDeathSerialSamplingModel.crossIndex(k, cladogenetic, epoch, i, j);
            case MIGRATION:
                return MultiTypeBirthDeathSerialSamplingModel.migrationIndex(k, cladogenetic, epoch, i, j);
            default:
                throw new IllegalArgumentException("no natural rates in the rate block " + block);
        }
    }

    private static double[] perType(MultiTypeBirthDeathSerialSamplingModel model, double[] natural, int dim,
                                    int block) {
        int epochs = model.getEpochCount();
        int types = model.getTypeCount();
        double[] out = new double[dim];
        for (int e = 0; e < epochs; e++) {
            for (int i = 0; i < types; i++) {
                double g = natural[naturalIndex(model, block, e, i, -1)];
                if (dim == epochs * types) out[e * types + i] = g; else out[dim == 1 ? 0 : i] += g;
            }
        }
        return out;
    }

    private static double[] perPair(MultiTypeBirthDeathSerialSamplingModel model, double[] natural, int dim,
                                    int block) {
        int epochs = model.getEpochCount();
        int types = model.getTypeCount();
        int pairs = types * (types - 1);
        double[] out = new double[dim];
        for (int e = 0; e < epochs; e++) {
            int p = 0;
            for (int i = 0; i < types; i++) {
                for (int j = 0; j < types; j++) {
                    if (i == j) continue;
                    double g = natural[naturalIndex(model, block, e, i, j)];
                    if (dim == epochs * pairs) out[e * pairs + p] = g; else out[dim == 1 ? 0 : p] += g;
                    p++;
                }
            }
        }
        return out;
    }

    private static Parameter fixedEffects(GeneralizedLinearModel glm) {
        int count = glm.getNumberOfFixedEffects();
        if (count == 1) return glm.getFixedEffect(0);
        Parameter[] effects = new Parameter[count];
        for (int j = 0; j < count; j++) effects[j] = glm.getFixedEffect(j);
        String id = glm.getId() != null ? glm.getId() : glm.getModelName();
        return new CompoundParameter(id + ".fixedEffects", effects);
    }

    private static void directChild(MultiTypeBirthDeathSerialSamplingModel model, WrtParameter role) {
        if (model.isEpidemiological()) {
            throw new IllegalArgumentException(prefix(model) + "has no <" + role.getName() + ">: it uses <R0>, <D> "
                    + "and <S>");
        }
    }

    private static void epidemiologicalChild(MultiTypeBirthDeathSerialSamplingModel model, WrtParameter role) {
        if (!model.isEpidemiological()) {
            throw new IllegalArgumentException(prefix(model) + "has no <" + role.getName() + ">: it uses the direct "
                    + "form");
        }
    }

    private static String prefix(MultiTypeBirthDeathSerialSamplingModel model) {
        return "the model " + (model.getId() != null ? model.getId() : model.getModelName()) + " ";
    }

    private static IllegalArgumentException missing(MultiTypeBirthDeathSerialSamplingModel model, WrtParameter role) {
        return new IllegalArgumentException(prefix(model) + "has no <" + role.getName() + ">");
    }
}
