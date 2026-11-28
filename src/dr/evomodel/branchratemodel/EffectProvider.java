/*
 * EffectProvider.java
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
import dr.inference.model.AbstractModel;
import dr.inference.model.Model;
import dr.inference.model.Parameter;
import dr.inference.model.Variable;

/**
 * A term of the linear predictor (log rate) in BranchSpecificFixedEffects.Default: {@link Linear} for
 * coefficient * x with a covariate x (intercept, categories, time covariates, log branch rates), and
 * {@link PowerLaw} for the power-law time effect, {@code <timeEffect model="powerLawAverage">}.
 *
 * @author Marc A. Suchard
 * @author Philippe Lemey
 * @author Xiang Ji
 */
public interface EffectProvider {

    /** This term of the linear predictor for the branch above node, given its coefficient. */
    double getEffect(Tree tree, NodeRef node, double coefficient);

    /** d getEffect / d coefficient: the design-vector entry used by the gradients. */
    double getDifferential(Tree tree, NodeRef node, double coefficient);

    /**
     * coefficient * x, with x = covariate.getBranchValue(tree, node).
     * An AbstractModel so that Default hears changes in the covariate's model; this is for totalEvidence, which
     * samples timeConstraint.
     */
    class Linear extends AbstractModel implements EffectProvider {

        private final ContinuousBranchValueProvider covariate;

        public Linear(ContinuousBranchValueProvider covariate) {
            this(covariate, covariate);
        }

        /** source: the model whose changes change the covariate (not added if it is not a Model). */
        public Linear(ContinuousBranchValueProvider covariate, Object source) {
            super("linearEffect");
            this.covariate = covariate;
            if (source instanceof Model) {
                addModel((Model) source);
            }
        }

        @Override
        public double getEffect(Tree tree, NodeRef node, double coefficient) {
            return coefficient * covariate.getBranchValue(tree, node);
        }

        @Override
        public double getDifferential(Tree tree, NodeRef node, double coefficient) {
            return covariate.getBranchValue(tree, node);
        }

        @Override
        protected void handleModelChangedEvent(Model model, Object object, int index) {
            fireModelChanged();
        }

        @Override
        protected void handleVariableChangedEvent(Variable variable, int index, Parameter.ChangeType type) { }

        @Override
        protected void storeState() { }

        @Override
        protected void restoreState() { }

        @Override
        protected void acceptState() { }
    }

    /**
     * log of the mean of max(t, T)^coefficient over the branch [t1, t2] (child and parent heights), with threshold
     * T >= 0 (T = 0: no threshold). With a log link, the location is then the branch average of the power-law rate
     * exp(other terms) * max(t, T)^coefficient. At coefficient = 1 the mean is the threshold-adjusted midpoint.
     * Without a threshold the mean is infinite for coefficient <= -1 on branches that end at height 0.
     * An AbstractModel so that Default hears changes in the threshold; this is for totalEvidence, which samples
     * timeConstraint.
     */
    class PowerLaw extends AbstractModel implements EffectProvider {

        private final Parameter threshold; // null: no threshold

        public PowerLaw(Parameter threshold) {
            super("powerLawTimeEffect");
            this.threshold = threshold;
            if (threshold != null) {
                addVariable(threshold);
            }
        }

        @Override
        public double getEffect(Tree tree, NodeRef node, double coefficient) {
            return logMean(tree.getNodeHeight(node), tree.getNodeHeight(tree.getParent(node)), coefficient, getThreshold());
        }

        @Override
        public double getDifferential(Tree tree, NodeRef node, double coefficient) {
            return logMeanDerivative(tree.getNodeHeight(node), tree.getNodeHeight(tree.getParent(node)), coefficient,
                    getThreshold());
        }

        private double getThreshold() {
            return (threshold == null) ? 0.0 : threshold.getParameterValue(0);
        }

        /** log of the mean of max(t, T)^b over [t1, t2]. */
        public static double logMean(double t1, double t2, double b, double T) {
            if (t2 <= T) {                                  // entirely younger than the threshold
                return b * Math.log(T);
            }
            final double length = t2 - t1;
            if (!(length > 0.0)) {                          // zero-length branch: limit
                return b * Math.log(Math.max(t1, T));
            }
            double i0 = 0.0;
            double lo = t1;
            if (t1 < T) {                                   // flat part [t1, T]
                i0 += Math.exp(b * Math.log(T)) * (T - t1);
                lo = T;
            }
            final double s = b + 1.0;
            if (lo == 0.0) {                                // branch ends at the present, no threshold
                if (s <= 0.0) {
                    return Double.POSITIVE_INFINITY;        // integral_0 t^b dt diverges
                }
                i0 += Math.exp(s * Math.log(t2)) / s;
            } else {
                final double L = Math.log1p((t2 - lo) / lo); // log(t2 / lo), accurate for short segments
                i0 += Math.exp(s * Math.log(lo)) * L * phi1(s * L);
            }
            return Math.log(i0) - Math.log(length);
        }

        /** d/db of logMean: the max(t, T)^b-weighted mean of log max(t, T) over [t1, t2]. */
        public static double logMeanDerivative(double t1, double t2, double b, double T) {
            if (t2 <= T) {
                return Math.log(T);
            }
            if (!(t2 - t1 > 0.0)) {
                return Math.log(Math.max(t1, T));
            }
            double i0 = 0.0;
            double i1 = 0.0;
            double lo = t1;
            if (t1 < T) {
                final double logT = Math.log(T);
                final double flat = Math.exp(b * logT) * (T - t1);
                i0 += flat;
                i1 += flat * logT;
                lo = T;
            }
            final double s = b + 1.0;
            if (lo == 0.0) {
                if (s <= 0.0) {
                    return Double.NEGATIVE_INFINITY;
                }
                final double logC = Math.log(t2);
                final double cs = Math.exp(s * logC);
                i0 += cs / s;
                i1 += cs * (logC / s - 1.0 / (s * s));
            } else {
                final double logA = Math.log(lo);
                final double L = Math.log1p((t2 - lo) / lo);
                final double as = Math.exp(s * logA);
                final double p1 = phi1(s * L);
                i0 += as * L * p1;
                i1 += as * (logA * L * p1 + L * L * phi2(s * L));
            }
            return i1 / i0;
        }

        /** (e^x - 1) / x */
        private static double phi1(double x) {
            return (Math.abs(x) > 1E-5) ? Math.expm1(x) / x : 1.0 + x * (0.5 + x / 6.0);
        }

        /** integral_0^1 w e^(x w) dw = (x e^x - expm1(x)) / x^2 */
        private static double phi2(double x) {
            return (Math.abs(x) > 1E-3) ? (x * Math.exp(x) - Math.expm1(x)) / (x * x)
                    : 0.5 + x * (1.0 / 3.0 + x * (1.0 / 8.0 + x / 30.0));
        }

        @Override
        protected void handleModelChangedEvent(Model model, Object object, int index) { }

        @Override
        protected void handleVariableChangedEvent(Variable variable, int index, Parameter.ChangeType type) {
            // nothing cached; AbstractModel.variableChangedEvent fires the model-changed event
        }

        @Override
        protected void storeState() { }

        @Override
        protected void restoreState() { }

        @Override
        protected void acceptState() { }
    }
}
