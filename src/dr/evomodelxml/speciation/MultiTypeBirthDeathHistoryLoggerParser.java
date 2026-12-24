/*
 * MultiTypeBirthDeathHistoryLoggerParser.java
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

package dr.evomodelxml.speciation;

import dr.evolution.tree.Tree;
import dr.evomodel.speciation.SpeciationLikelihood;
import dr.evomodel.speciation.MultiTypeBirthDeathLogger;
import dr.inference.model.Likelihood;
import dr.xml.*;

import java.util.Collections;
import java.util.logging.Logger;

/**
 * @author Yucai Shao
 */
public class MultiTypeBirthDeathHistoryLoggerParser extends AbstractXMLObjectParser {

    public static final String MULTI_TYPE_BIRTH_DEATH_HISTORY_LOGGER = "multiTypeBirthDeathHistoryLogger";

    public static final String EVENTS = "events";

    public String getParserName() {
        return MULTI_TYPE_BIRTH_DEATH_HISTORY_LOGGER;
    }

    public Object parseXMLObject(XMLObject xo) throws XMLParseException {
        SpeciationLikelihood likelihood = (SpeciationLikelihood) xo.getChild(SpeciationLikelihood.class);
        String id = xo.getId() != null ? xo.getId() : MultiTypeBirthDeathLogger.HISTORY_PREFIX;
        MultiTypeBirthDeathLogger logger;
        try {
            MultiTypeBirthDeathLogger.Events events = MultiTypeBirthDeathLogger.Events.parse(
                    xo.getAttribute(EVENTS, MultiTypeBirthDeathLogger.Events.BOTH.getLabel()));
            logger = new MultiTypeBirthDeathLogger(id, Collections.<Likelihood>singletonList(likelihood), true,
                    events);
        } catch (IllegalArgumentException iae) {
            throw new XMLParseException(iae.getMessage());
        }
        Tree tree = likelihood.getTree();
        Logger.getLogger("dr.evomodel").info("Logging multi-type birth-death type histories of tree "
                + (tree.getId() != null ? tree.getId() : "(no id)") + " as traits "
                + MultiTypeBirthDeathLogger.NODE_TYPE_TRAIT + ", "
                + MultiTypeBirthDeathLogger.HISTORY_TRAIT + " and "
                + logger.getCountTraitName());
        return logger;
    }

    public String getParserDescription() {
        return "Logs a posterior type history of one multi-type birth-death tree per state: node types as "
                + MultiTypeBirthDeathLogger.NODE_TYPE_TRAIT + ", the realized type changes along each branch as "
                + MultiTypeBirthDeathLogger.HISTORY_TRAIT + ", and their count per branch as "
                + MultiTypeBirthDeathLogger.MIGRATIONS_TRAIT + ", "
                + MultiTypeBirthDeathLogger.CROSS_BIRTHS_TRAIT + " or "
                + MultiTypeBirthDeathLogger.TYPE_CHANGES_TRAIT + " as the events attribute selects. Reporting one "
                + "mechanism alone leaves gaps in the path, so only both gives a history that reads back as a "
                + "continuous walk from a parent's type to its child's. The post-processing tools hard-code the "
                + "attribute name \"history\", so to feed them log the branch trait through a trait element "
                + "carrying tag=\"history\"; under its own name they report no jumps rather than an error.";
    }

    public Class getReturnType() {
        return MultiTypeBirthDeathLogger.class;
    }

    public XMLSyntaxRule[] getSyntaxRules() {
        return rules;
    }

    private final XMLSyntaxRule[] rules = {
            new ElementRule(SpeciationLikelihood.class, "the speciationLikelihood whose tree is logged"),
            AttributeRule.newStringRule(EVENTS, true, "which type changes on the sampled tree to report: migration, crossBirth or both (default both)")
    };
}
