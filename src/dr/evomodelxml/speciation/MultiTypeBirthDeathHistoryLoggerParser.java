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

    public String getParserName() {
        return MULTI_TYPE_BIRTH_DEATH_HISTORY_LOGGER;
    }

    public Object parseXMLObject(XMLObject xo) throws XMLParseException {
        SpeciationLikelihood likelihood = (SpeciationLikelihood) xo.getChild(SpeciationLikelihood.class);
        String id = xo.getId() != null ? xo.getId() : MultiTypeBirthDeathLogger.HISTORY_PREFIX;
        MultiTypeBirthDeathLogger logger;
        try {
            logger = new MultiTypeBirthDeathLogger(id, Collections.<Likelihood>singletonList(likelihood), true);
        } catch (IllegalArgumentException iae) {
            throw new XMLParseException(iae.getMessage());
        }
        Tree tree = likelihood.getTree();
        Logger.getLogger("dr.evomodel").info("Logging multi-type birth-death type histories of tree "
                + (tree.getId() != null ? tree.getId() : "(no id)") + " as traits "
                + MultiTypeBirthDeathLogger.NODE_TYPE_TRAIT + " and "
                + MultiTypeBirthDeathLogger.MIGRATIONS_TRAIT);
        return logger;
    }

    public String getParserDescription() {
        return "Logs a posterior type history of one multi-type birth-death tree per state, with node types and "
                + "branch migrations as the tree traits " + MultiTypeBirthDeathLogger.NODE_TYPE_TRAIT + " and "
                + MultiTypeBirthDeathLogger.MIGRATIONS_TRAIT + ".";
    }

    public Class getReturnType() {
        return MultiTypeBirthDeathLogger.class;
    }

    public XMLSyntaxRule[] getSyntaxRules() {
        return rules;
    }

    private final XMLSyntaxRule[] rules = {
            new ElementRule(SpeciationLikelihood.class, "the speciationLikelihood whose tree is logged")
    };
}
