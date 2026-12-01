/*
 * MultiTypeBirthDeathEventCountsLoggerParser.java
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

import dr.evomodel.speciation.MultiTypeBirthDeathLogger;
import dr.inference.model.Likelihood;
import dr.xml.*;

import java.util.ArrayList;
import java.util.List;
import java.util.logging.Logger;

/**
 * @author Yucai Shao
 */
public class MultiTypeBirthDeathEventCountsLoggerParser extends AbstractXMLObjectParser {

    public static final String MULTI_TYPE_BIRTH_DEATH_EVENT_COUNTS_LOGGER = "multiTypeBirthDeathEventCountsLogger";

    public String getParserName() {
        return MULTI_TYPE_BIRTH_DEATH_EVENT_COUNTS_LOGGER;
    }

    public Object parseXMLObject(XMLObject xo) throws XMLParseException {
        List<Likelihood> likelihoods = new ArrayList<Likelihood>();
        for (int i = 0; i < xo.getChildCount(); i++) {
            Object child = xo.getChild(i);
            if (child instanceof Likelihood) likelihoods.add((Likelihood) child);
        }
        String id = xo.getId() != null ? xo.getId() : MultiTypeBirthDeathLogger.COUNTS_PREFIX;
        MultiTypeBirthDeathLogger logger;
        try {
            logger = new MultiTypeBirthDeathLogger(id, likelihoods, false);
        } catch (IllegalArgumentException iae) {
            throw new XMLParseException(iae.getMessage());
        }
        int trees = logger.getTreeCount();
        Logger.getLogger("dr.evomodel").info("Logging expected multi-type birth-death event counts (columns " + id
                + ".*) over " + trees + (trees == 1 ? " tree" : " trees"));
        return logger;
    }

    public String getParserDescription() {
        return "Logs the posterior expected event counts of multi-type birth-death trees of one model, summed over "
                + "the trees: transmissions, migrations, births, deaths and lineages unsampled at the present, split "
                + "into those on the sampled tree and those in unsampled subtrees.";
    }

    public Class getReturnType() {
        return MultiTypeBirthDeathLogger.class;
    }

    public XMLSyntaxRule[] getSyntaxRules() {
        return rules;
    }

    private final XMLSyntaxRule[] rules = {
            new ElementRule(Likelihood.class, "speciationLikelihoods of one model, or compounds of them",
                    1, Integer.MAX_VALUE)
    };
}
