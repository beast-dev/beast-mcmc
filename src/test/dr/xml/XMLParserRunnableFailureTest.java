/*
 * XMLParserRunnableFailureTest.java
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

package test.dr.xml;

import dr.xml.AbstractXMLObjectParser;
import dr.xml.AttributeRule;
import dr.xml.Spawnable;
import dr.xml.XMLObject;
import dr.xml.XMLParseException;
import dr.xml.XMLParser;
import dr.xml.XMLSyntaxRule;
import junit.framework.TestCase;

import java.io.StringReader;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;

/**
 * A runnable element (an MCMC chain, for example) is run in a thread of its own. If it dies with
 * an exception, the parse has to stop with that exception: BEAST relies on this to report the
 * failure and to exit with an error status. Before, the parse carried on with the rest of the
 * document and BEAST exited with status 0.
 */
public class XMLParserRunnableFailureTest extends TestCase {

    private static final String MESSAGE = "An error was encountered. Terminating BEAST";

    private final List<String> started = Collections.synchronizedList(new ArrayList<String>());

    private class Task implements Spawnable {
        private final String id;
        private final String failure;
        private final boolean spawn;

        Task(String id, String failure, boolean spawn) {
            this.id = id;
            this.failure = failure;
            this.spawn = spawn;
        }

        @Override
        public void run() {
            started.add(id);
            if (failure.equals("exception")) {
                throw new IllegalStateException(MESSAGE);
            } else if (failure.equals("error")) {
                throw new StackOverflowError(MESSAGE);
            }
        }

        @Override
        public boolean getSpawnable() {
            return spawn;
        }
    }

    private XMLParser newParser() {
        XMLParser parser = new XMLParser(false, false, true, null);
        parser.addXMLObjectParser(new AbstractXMLObjectParser() {
            @Override
            public Object parseXMLObject(XMLObject xo) throws XMLParseException {
                return new Task(xo.getId(), xo.getAttribute("failure", "none"), xo.getAttribute("spawn", true));
            }

            @Override
            public XMLSyntaxRule[] getSyntaxRules() {
                return new XMLSyntaxRule[]{
                        AttributeRule.newStringRule("failure", true),
                        AttributeRule.newBooleanRule("spawn", true)
                };
            }

            @Override
            public String getParserDescription() {
                return "A task that records that it was run and then, if asked to, fails.";
            }

            @Override
            public Class getReturnType() {
                return Task.class;
            }

            @Override
            public String getParserName() {
                return "task";
            }
        });
        return parser;
    }

    private void run(XMLParser parser, String elements) throws Exception {
        parser.parse(new StringReader("<beast>" + elements + "</beast>"), true);
    }

    private List<String> sortedStarted() {
        List<String> sorted = new ArrayList<String>(started);
        Collections.sort(sorted);
        return sorted;
    }

    public void testAllRunWithoutFailure() throws Exception {
        run(newParser(), "<task id=\"a\"/><task id=\"b\" spawn=\"false\"/>"
                + "<concurrent><task id=\"c\"/><task id=\"d\"/></concurrent><task id=\"e\"/>");

        assertEquals(Arrays.asList("a", "b", "c", "d", "e"), sortedStarted());
    }

    public void testFailureInThreadStopsParse() throws Exception {
        try {
            run(newParser(), "<task id=\"a\"/><task id=\"b\" failure=\"exception\"/><task id=\"c\"/>");
            fail("the parse finished although a runnable element failed");
        } catch (IllegalStateException e) {
            // the exception itself, so that its message and stack trace can be reported
            assertEquals(MESSAGE, e.getMessage());
            assertEquals(Task.class.getName(), e.getStackTrace()[0].getClassName());
        }

        // nothing after the failed element is run
        assertEquals(Arrays.asList("a", "b"), sortedStarted());
    }

    public void testFailureWithoutThreadIsTheSame() throws Exception {
        try {
            run(newParser(), "<task id=\"a\" failure=\"exception\" spawn=\"false\"/><task id=\"b\"/>");
            fail("the parse finished although a runnable element failed");
        } catch (IllegalStateException e) {
            assertEquals(MESSAGE, e.getMessage());
        }

        assertEquals(Collections.singletonList("a"), sortedStarted());
    }

    public void testFailureInConcurrentStopsParse() throws Exception {
        try {
            run(newParser(), "<concurrent><task id=\"a\"/><task id=\"b\" failure=\"exception\"/>"
                    + "<task id=\"c\"/></concurrent><task id=\"d\"/>");
            fail("the parse finished although a runnable element failed");
        } catch (IllegalStateException e) {
            assertEquals(MESSAGE, e.getMessage());
        }

        // the concurrent elements are all run, and nothing after them
        assertEquals(Arrays.asList("a", "b", "c"), sortedStarted());
    }

    public void testErrorIsWrapped() throws Exception {
        try {
            run(newParser(), "<task id=\"a\" failure=\"error\"/><task id=\"b\"/>");
            fail("the parse finished although a runnable element failed");
        } catch (RuntimeException e) {
            // as a RuntimeException, which BEAST reports and exits on
            assertTrue(e.getCause() instanceof StackOverflowError);
            assertEquals(MESSAGE, e.getCause().getMessage());
        }

        assertEquals(Collections.singletonList("a"), sortedStarted());
    }

    public void testParserCanBeUsedAgainAfterFailure() throws Exception {
        XMLParser parser = newParser();
        try {
            run(parser, "<task id=\"a\" failure=\"exception\"/>");
            fail("the parse finished although a runnable element failed");
        } catch (IllegalStateException e) {
            assertEquals(MESSAGE, e.getMessage());
        }

        // the failure is not reported a second time
        parser.reset();
        run(parser, "<task id=\"a\"/><task id=\"b\"/>");

        assertEquals(Arrays.asList("a", "a", "b"), sortedStarted());
    }

    /**
     * A handler for the whole application (BEAST's -fail_threads option sets one that exits)
     * still gets the exception.
     */
    public void testDefaultHandlerIsStillCalled() throws Exception {
        final List<Throwable> handled = Collections.synchronizedList(new ArrayList<Throwable>());
        final Thread.UncaughtExceptionHandler previous = Thread.getDefaultUncaughtExceptionHandler();
        Thread.setDefaultUncaughtExceptionHandler(new Thread.UncaughtExceptionHandler() {
            @Override
            public void uncaughtException(Thread t, Throwable e) {
                handled.add(e);
            }
        });
        try {
            run(newParser(), "<task id=\"a\" failure=\"exception\"/>");
            fail("the parse finished although a runnable element failed");
        } catch (IllegalStateException e) {
            assertEquals(1, handled.size());
            assertSame(e, handled.get(0));
        } finally {
            Thread.setDefaultUncaughtExceptionHandler(previous);
        }
    }
}
