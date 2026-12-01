/*
 * BeastMain.java
 *
 * Copyright © 2002-2025 the BEAST Development Team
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

package dr.app.beast;

import beagle.BeagleFlag;
import beagle.BeagleInfo;
import dr.app.checkpoint.BeastCheckpointer;
import dr.app.plugin.PluginLoader;
import dr.app.util.Arguments;
import dr.app.util.MacDesktopIntegration;
import dr.app.util.OSType;
import dr.app.util.Utils;
import dr.inference.loggers.ResumedLogFile;
import dr.inference.mcmc.ChainContext;
import dr.inference.mcmc.MCMC;
import dr.inference.mcmcmc.ChainSet;
import dr.inference.mcmcmc.IndependentChainSet;
import dr.inference.mcmc.RuntimeOverrides;
import dr.inference.mcmcmc.MCMCMCOptions;
import dr.inference.mcmcmc.MultiChainRunner;
import dr.inference.mcmcmc.TemperedChainSet;
import dr.inference.operators.OperatorSchedule;
import dr.inference.state.Factory;
import dr.math.MathUtils;
import dr.util.*;
import dr.xml.XMLParser;
import dr.app.util.SimpleAboutDialog;
import jam.util.IconUtils;

import javax.swing.*;
import java.awt.*;
import java.io.File;
import java.io.FileOutputStream;
import java.io.FileReader;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Iterator;
import java.util.List;
import java.util.Locale;
import java.util.logging.*;

public class BeastMain {

    private final static Version version = new BeastVersion();

    private static final String CITATION_FILE_SUFFIX = ".citations.txt";

    private static final String CHKPT_OVERRULE = "checkpointOverrule";

    private final Logger citationLogger;
    private final Logger infoLogger;
    private final Logger errorLogger;

    static class BeastConsoleApp extends jam.console.ConsoleApplication {
        XMLParser parser = null;
        volatile MultiChainRunner runner = null;
        public final static String backgroundColor =  "#35484F";
        public final static String foregroundColor = "#CBB944";

        public BeastConsoleApp(String nameString, String titleString, String aboutString, javax.swing.Icon icon) throws IOException {
            super(nameString, titleString, aboutString, Color.decode(backgroundColor), Color.decode(foregroundColor), icon, false);
            getDefaultFrame().setDefaultCloseOperation(WindowConstants.DO_NOTHING_ON_CLOSE);
        }

        public void doStop() {
            if (runner != null) {
                runner.pleaseStop();
            }
            Iterator iter = parser.getThreads();
            while (iter.hasNext()) {
                Thread thread = (Thread) iter.next();
                thread.interrupt();
                //noinspection removal
//                thread.stop(); // http://java.sun.com/j2se/1.5.0/docs/guide/misc/threadPrimitiveDeprecation.html
            }
        }

        public void setTitle(String title) {
            getDefaultFrame().setTitle(title);
        }
    }

    public BeastMain(File inputFile, BeastConsoleApp consoleApp, int maxErrorCount, final boolean verbose,
                     boolean parserWarning, boolean strictXML, List<String> additionalParsers,
                     RunConfiguration runConfiguration) {


        if (inputFile == null) {
            throw new RuntimeException("Error: no input file specified");
        }

        String fileName = inputFile.getName();

        infoLogger = Logger.getLogger("dr.apps.beast");

        try {

            FileReader fileReader = new FileReader(inputFile);

            ChainFactory chainFactory = new ChainFactory(fileName, additionalParsers, verbose, parserWarning, strictXML, version);

            XMLParser parser = chainFactory.newParser();

            if (consoleApp != null) {
                consoleApp.parser = parser;
            }

            // Add a handler to handle warnings and errors. This is a ConsoleHandler
            // so the messages will go to StdOut..
            Logger logger = Logger.getLogger("dr");

            Handler messageHandler = new MessageLogHandler();
            messageHandler.setFilter(new Filter() {
                public boolean isLoggable(LogRecord record) {
                    return record.getLevel().intValue() < Level.WARNING.intValue();
                }
            });
            logger.addHandler(messageHandler);

            // Add a handler to handle warnings and errors. This is a ConsoleHandler
            // so the messages will go to StdErr..
            Handler errorHandler = new ConsoleHandler();
            errorHandler.setFilter(new Filter() {
                public boolean isLoggable(LogRecord record) {
                    if (verbose) {
                        return record.getLevel().intValue() >= Level.WARNING.intValue();
                    } else {
                        return record.getLevel().intValue() >= Level.SEVERE.intValue();
                    }
                }
            });

            infoLogger.addHandler(errorHandler);

            citationLogger = Logger.getLogger("dr.util.citations");

            if (Boolean.parseBoolean(System.getProperty("output_citations"))) {
                String fileNamePrefix = (System.getProperty("file.name.prefix") != null ? System.getProperty("file.name.prefix") : "");
                String citationFileName;
                if (System.getProperty("citations.filename") != null) {
                    citationFileName = fileNamePrefix + System.getProperty("citations.filename");
                } else {
                    citationFileName = fileNamePrefix + fileName.substring(0, fileName.toLowerCase().indexOf(".xml")) + CITATION_FILE_SUFFIX;
                }

                FileOutputStream citationStream = new FileOutputStream(OutputFileHelper.resolveOutputFile(
                        citationFileName, null, OutputFileHelper.getExplicitOutputDirectory()));
                //Handler citationHandler = new MessageLogHandler(citationStream);
                Handler citationHandler = CitationLogHandler.getHandler(citationStream);
                citationLogger.addHandler(citationHandler);
            }

            logger.setUseParentHandlers(false);

            infoLogger.info("Parsing XML file: " + fileName);
            infoLogger.info("  File encoding: " + fileReader.getEncoding());

            // This is a special logger that is for logging numerical and statistical errors
            // during the MCMC run. It will tolerate up to maxErrorCount before throwing a
            // RuntimeException to shut down the run.
            errorLogger = Logger.getLogger("error");
            messageHandler = new ErrorLogHandler(maxErrorCount);
            messageHandler.setLevel(Level.WARNING);
            errorLogger.addHandler(messageHandler);

            PluginLoader.loadPlugins(parser);

            // Install the checkpointer. This creates a factory that returns
            // appropriate savers and loaders according to the user's options.
            // new BeastCheckpointer();

            // if any of these properties is not null, overrule XML checkpointing settings
            if (System.getProperty(BeastCheckpointer.SAVE_STATE_FILE, null) != null ||
                    System.getProperty(BeastCheckpointer.SAVE_STATE_AT, null) != null ||
                    System.getProperty(BeastCheckpointer.SAVE_STATE_EVERY, null) != null ||
                    System.getProperty(BeastCheckpointer.LOAD_STATE_FILE, null) != null ||
                    System.getProperty(BeastCheckpointer.SAVE_STATE_TIME, null) != null) {
                System.setProperty(CHKPT_OVERRULE, "true");
            }

            if (Boolean.parseBoolean(System.getProperty(CHKPT_OVERRULE, "false"))) {
                BeastCheckpointer.getInstance(null, -1, -1, false);
                infoLogger.info("Overriding checkpointing settings in the provided XML file");
            }

            chainFactory.readDocument(fileReader);
            fileReader.close();

            if (runConfiguration.isSingleChain()) {

                ConvergenceMonitor monitor = null;
                if (runConfiguration.hasDiagnostics()) {
                    monitor = prepareSingleChainDiagnostics(fileName);
                }

                // just parse the file running all threads...
                parser.parse(chainFactory.getDocument(), true);

                if (monitor != null) {
                    monitor.stop();
                }

            } else {

                List<SampleCollector> collectors = new ArrayList<SampleCollector>();
                List<ChainSet> sets = buildChainSets(chainFactory, parser, runConfiguration, logger, collectors);

                MultiChainRunner runner = new MultiChainRunner(sets, runConfiguration.getChainThreads());
                if (consoleApp != null) {
                    consoleApp.runner = runner;
                }

                ConvergenceMonitor monitor = null;
                if (!collectors.isEmpty()) {
                    monitor = new ConvergenceMonitor(sets, collectors, getConvergenceLogFile(fileName,
                            runConfiguration.getIndependentChainCount() > 1 ? ".chain1" : ""));
                    monitor.start();
                    // the diagnostics are shown with each line of the screen log
                    multiChainScreenLog.setDiagnosticsSource(monitor::getDiagnostics);
                }

                runner.run();

                if (monitor != null) {
                    monitor.stop();
                }
            }

        } catch (java.io.IOException ioe) {
            infoLogger.severe("File error: " + ioe.getMessage());
            throw new RuntimeException("Terminate");
        } catch (org.xml.sax.SAXParseException spe) {
            if (spe.getMessage() != null && spe.getMessage().equals("Content is not allowed in prolog")) {
                infoLogger.severe("Parsing error - the input file, " + fileName + ", is not a valid XML file.");
            } else {
                infoLogger.severe("Error running file: " + fileName);
                infoLogger.severe("Parsing error - poorly formed XML (possibly not an XML file):\n" +
                        spe.getMessage());
            }
            throw new RuntimeException("Terminate");
        } catch (org.w3c.dom.DOMException dome) {
            infoLogger.severe("Error running file: " + fileName);
            infoLogger.severe("Parsing error - poorly formed XML:\n" +
                    dome.getMessage());
            throw new RuntimeException("Terminate");
        } catch (dr.xml.XMLParseException pxe) {
            // Leave the printing of the stack trace until the end - too noisy otherwise
            //pxe.printStackTrace(System.err);
            if (pxe.getMessage() != null && pxe.getMessage().equals("Unknown root document element, beauti")) {
                infoLogger.severe("Error running file: " + fileName);
                infoLogger.severe(
                        "The file you just tried to run in BEAST is actually a BEAUti document.\n" +
                                "Although this uses XML, it is not a format that BEAST understands.\n" +
                                "These files are used by BEAUti to save and load your settings so that\n" +
                                "you can go back and alter them. To generate a BEAST file you must\n" +
                                "select the 'Generate BEAST File' option, either from the File menu or\n" +
                                "the button at the bottom right of the window.");

            } else {
                infoLogger.severe(
                        "\n******\nError in input BEAST XML file, " + fileName + ":\n" +
                        pxe.getMessage() +
                        "\n******\n"
                );
            }
            throw new RuntimeException("Terminate");
        } catch (RuntimeException rex) {

            if (rex.getMessage() != null && rex.getMessage().startsWith("The initial posterior is zero")) {
                infoLogger.severe("Error running file: " + fileName);
                infoLogger.severe(
                        "The initial model is invalid because state has a zero probability.\n\n" +
                                "If the log likelihood of the tree is -Inf, this may be because the\n" +
                                "initial, random tree is so large that it has an extremely bad\n" +
                                "likelihood which is being rounded to zero.\n\n" +
                                "Alternatively, it may be that the product of starting mutation rate\n" +
                                "and tree height is extremely small or extremely large. \n\n" +
                                "Finally, it may be that the initial state is incompatible with\n" +
                                "one or more 'hard' constraints (on monophyly or bounds on parameter\n" +
                                "values. This will result in Priors with zero probability.\n\n" +
                                "The individual components of the posterior are as follows:\n" +
                                rex.getMessage() + "\n" +
                                "For more information go to <http://beast.community>.");
            } else {
                // This call never returns as another RuntimeException exception is raised by
                // the error log handler???
                infoLogger.warning("Error running file: " + fileName);
                System.err.println("Fatal exception: " + rex.getMessage());
                rex.printStackTrace(System.err);
                System.err.flush();
            }
            throw new RuntimeException("Terminate");
        } catch (Exception ex) {
            infoLogger.warning("Error running file: " + fileName);
            infoLogger.severe("Fatal exception: " + ex.getMessage());
            System.err.println("Fatal exception: " + ex.getMessage());
            ex.printStackTrace(System.err);
            System.err.flush();
            throw new RuntimeException("Terminate");
        }

        try {
            dr.evomodel.treedatalikelihood.BeagleDataLikelihoodDelegate.releaseAllBeagleInstances();
            dr.evomodel.coalescent.structured.BeagleBastaLikelihoodDelegate.releaseAllBeagleBastaInstances();
        } catch (Throwable e) {
           throw new RuntimeException("Terminate");
        }
    }

    /**
     * Builds the models for every chain, one at a time, all with the one parser that has
     * already been set up. Parsing messages are only shown for the first chain.
     */
    private List<ChainSet> buildChainSets(ChainFactory chainFactory, XMLParser parser,
                                          RunConfiguration runConfiguration,
                                          Logger logger,
                                          List<SampleCollector> collectors) throws dr.xml.XMLParseException {

        MCMCMCOptions mc3Options = runConfiguration.getMCMCMCOptions();
        double[] chainTemperatures = mc3Options.getChainTemperatures();
        int independentChainCount = runConfiguration.getIndependentChainCount();
        int temperedChainCount = runConfiguration.getTemperedChainCount();

        infoLogger.info("Running " + independentChainCount + " independent chain" +
                (independentChainCount > 1 ? "s" : "") +
                (temperedChainCount > 1 ? ", each with " + (temperedChainCount - 1) + " heated chain" +
                        (temperedChainCount > 2 ? "s" : "") +
                        " (" + runConfiguration.getTotalChainCount() + " chains in all)" : ""));
        if (temperedChainCount > 1) {
            infoLogger.info("Hot chain temperatures: ");
            for (int i = 1; i < chainTemperatures.length; i++) {
                infoLogger.info("Hot Chain " + i + ": " + chainTemperatures[i]);
            }
        }
        // how the chains share the processors
        for (String line : runConfiguration.getThreadingDescription(Runtime.getRuntime().availableProcessors())) {
            infoLogger.info(line);
        }

        // Each chain gets its own random number stream, seeded from the run's seed, so the
        // chains are independent and the run is reproducible. Each independent chain writes
        // its own output files (only its cold member writes them).
        ChainContext[][] contexts = new ChainContext[independentChainCount][temperedChainCount];
        ChainContext[] driverContexts = new ChainContext[independentChainCount];
        for (int k = 0; k < independentChainCount; k++) {
            String name = (independentChainCount > 1 ? "Chain " + (k + 1) : "Cold chain");
            String fileSuffix = (independentChainCount > 1 ? ".chain" + (k + 1) : "");
            for (int i = 0; i < temperedChainCount; i++) {
                contexts[k][i] = new ChainContext(i == 0 ? name : name + " hot " + i,
                        fileSuffix, i == 0, k == 0, nextChainSeed());
                infoLogger.info(contexts[k][i].getName() + " random number seed: " + contexts[k][i].getSeed());
            }
            driverContexts[k] = new ChainContext(name + " driver", fileSuffix, false, false, nextChainSeed());
        }

        if (independentChainCount > 1 || runConfiguration.hasDiagnostics()) {
            // the screen logs of the independent chains are shown as one
            multiChainScreenLog = new MultiChainScreenLog(independentChainCount,
                    runConfiguration.hasDiagnostics(), System.out);
            for (int k = 0; k < independentChainCount; k++) {
                // the screen log of a tempering set comes from whichever member is cold
                for (int i = 0; i < temperedChainCount; i++) {
                    contexts[k][i].setScreenFormatter(multiChainScreenLog.getFormatter(k));
                }
            }
        }

        List<ChainSet> sets = new ArrayList<ChainSet>();
        int built = 0;
        try {
            for (int k = 0; k < independentChainCount; k++) {
                MCMC[] chains = new MCMC[temperedChainCount];
                for (int i = 0; i < temperedChainCount; i++) {
                    // Building a model can take a while, so say which is being built. Printed, not
                    // logged, as the logger is off after the first.
                    built++;
                    System.out.println((built == 1 ? "\n" : "") + "Constructing chain " + built + " of " +
                            runConfiguration.getTotalChainCount() + ": " + contexts[k][i].getName() +
                            (built == 1 ? " (its messages follow; the others are the same)" : ""));
                    System.out.flush();

                    if (k > 0 || i > 0) {
                        // turn off all messages for subsequent parses (they will be the same as the
                        // first time).
                        logger.setLevel(Level.OFF);
                    }
                    // the one parser builds every chain, each from the same document
                    chains[i] = chainFactory.buildChain(parser, contexts[k][i]);
                }
                if (temperedChainCount > 1) {
                    sets.add(new TemperedChainSet(k, chains, contexts[k], driverContexts[k], mc3Options));
                } else {
                    sets.add(new IndependentChainSet(k, chains[0], contexts[k][0], driverContexts[k]));
                }
                if (runConfiguration.hasDiagnostics()) {
                    // keep the samples to compare the chains
                    SampleCollector collector = new SampleCollector("Chain " + (k + 1), chains);
                    collector.attach(chains);
                    collectors.add(collector);
                }
            }
        } finally {
            // restart messages
            logger.setLevel(Level.ALL);
        }

        // Checkpointing is set up by the command line options or by a checkpoint element in
        // the XML. A tempered set would also need its temperature permutation saved.
        if (temperedChainCount > 1 && Factory.INSTANCE != null) {
            throw new RuntimeException("Checkpointing is not yet available with parallel tempering (--mc3_chains)");
        }

        return sets;
    }

    private MultiChainScreenLog multiChainScreenLog = null;

    /**
     * Sets up the convergence diagnostics of a plain single chain, which is built and run by
     * parsing the XML. Its screen log is sent to a combined screen log (of one chain) and its
     * samples are collected from when it starts.
     *
     * @return the monitor, to be stopped after the run (it then gives its final report)
     */
    private ConvergenceMonitor prepareSingleChainDiagnostics(String fileName) {
        final MultiChainScreenLog screenLog = new MultiChainScreenLog(1, true, System.out);
        ChainContext.setSingleChainScreenFormatter(screenLog.getFormatter(0));

        final List<SampleCollector> collectors = new ArrayList<SampleCollector>();
        final ConvergenceMonitor monitor = new ConvergenceMonitor(null, collectors, getConvergenceLogFile(fileName, ""));
        monitor.start();

        final MCMC.ChainPreparer preparer = MCMC.getChainPreparer();
        MCMC.setChainPreparer(mcmc -> {
            if (preparer != null) {
                preparer.prepare(mcmc);
            }
            synchronized (collectors) {
                // only the first chain to start (there is usually only one)
                if (collectors.isEmpty()) {
                    MCMC[] chains = {mcmc};
                    SampleCollector collector = new SampleCollector("Chain 1", chains);
                    collector.attach(chains);
                    collectors.add(collector);
                    screenLog.setDiagnosticsSource(monitor::getDiagnostics);
                }
            }
        });
        return monitor;
    }

    /**
     * @param chainSuffix the suffix of the first chain's files, to find the state a resumed run starts from
     * @return the file for the convergence reports, named after the XML file
     */
    private static File getConvergenceLogFile(String xmlFileName, String chainSuffix) {
        String stem = xmlFileName;
        if (stem.toLowerCase().endsWith(".xml")) {
            stem = stem.substring(0, stem.length() - 4);
        }
        File file = FileHelpers.getFile(stem + ".convergence.log", System.getProperty("file.name.prefix"));
        if (Factory.INSTANCE != null && Factory.INSTANCE.getInitialStateLoader() != null) {
            // a run resumed from saved states
            if (Boolean.getBoolean(XMLParser.LOG_APPEND)) {
                return file; // added to by the convergence monitor
            }
            file = ResumedLogFile.renamed(file, Factory.INSTANCE.getInitialStateNumber(chainSuffix));
        }
        if (file.exists() && !Boolean.parseBoolean(System.getProperty("log.allow.overwrite", "false"))) {
            throw new RuntimeException("The convergence log file " + file.getName() + " already exists in the working directory." +
                    "\nTo allow it to be overwritten, use the '--overwrite' command line option.");
        }
        return file;
    }

    /**
     * @return a seed for a chain's random number stream, drawn from the run's generator
     */
    private static long nextChainSeed() {
        return 1 + MathUtils.nextInt(Integer.MAX_VALUE - 1);
    }

    public static void centreLine(String line, int pageWidth) {
        int n = pageWidth - line.length();
        int n1 = n / 2;
        for (int i = 0; i < n1; i++) {
            System.out.print(" ");
        }
        System.out.println(line);
    }

    public static void printTitle() {
        System.out.println();
        centreLine("BEAST " + version.getVersionString() + ", " + version.getDateString(), 60);
        centreLine("Bayesian Evolutionary Analysis Sampling Trees", 60);
        for (String creditLine : version.getCredits()) {
            centreLine(creditLine, 60);
        }
        System.out.println();

    }

    /**
     * Place a relative output file name (or file name stem) given on the command line in the
     * directory requested with the -output option. Absolute names and names given without
     * -output are returned unchanged.
     */
    private static String resolveOutputPath(String fileName) {
        File outputDirectory = OutputFileHelper.getExplicitOutputDirectory();
        if (outputDirectory == null || new File(fileName).isAbsolute()) {
            return fileName;
        }
        return new File(outputDirectory, fileName).getPath();
    }

    public static void printUsage(Arguments arguments) {

        arguments.printUsage("beast", "[<input-file-name>]");
        System.out.println();
        System.out.println("  Example: beast test.xml");
        System.out.println("  Example: beast --window test.xml");
        System.out.println("  Example: beast --help");
        System.out.println();
    }


    //Main method
    public static void main(String[] args) throws java.io.IOException {

        // There is a major issue with languages that use the comma as a decimal separator.
        // To ensure compatibility between programs in the package, enforce the US locale.
        Locale.setDefault(Locale.US);

        Arguments arguments = new Arguments(
                new Arguments.Option[]{

                        new Arguments.Section("General"),
                        new Arguments.Option("verbose","vb","Give verbose XML parsing messages"),
                        new Arguments.Option("warnings", null, "Show warning messages about BEAST XML file"),
                        new Arguments.Option("strict", "sx", "Fail on non-conforming BEAST XML file"),
                        new Arguments.Option("window", "w", "Provide a console window"),
                        new Arguments.Option("options", "o", "Display an options dialog"),
                        new Arguments.Option("working", "wd", "Change working directory to input file's directory"),
                        new Arguments.LongOption("seed", "s", "Specify a random number generator seed"),
                        new Arguments.StringOption("prefix","p",  "PREFIX", "Specify a prefix for all output log filenames"),
                        new Arguments.StringOption("output", "out", "DIRECTORY", "Specify an existing directory where output files should be written"),
                        new Arguments.Option("overwrite", "ow", "Allow overwriting of log files"),
                        new Arguments.IntegerOption("errors", "e", "Specify maximum number of numerical errors before stopping"),
                        new Arguments.IntegerOption("threads", "nt", "The maximum number of computational threads to use (default auto)"),
                        new Arguments.Option("fail_threads", "ft", "Exit with error on uncaught exception in thread"),
                        new Arguments.Option("ignore_versions", "i", "Ignore mismatches between XML and BEAST versions"),
                        new Arguments.Option("java", null, "Use Java only, no native implementations"),

                        new Arguments.Section("The chain"),
                        new Arguments.LongOption("chain_length", "cl", 1, Long.MAX_VALUE, "Run for this many states, whatever the XML file says"),
                        new Arguments.LongOption("log_every", "le", 1, Long.MAX_VALUE, "Log every this many states, whatever the XML file says"),
                        new Arguments.Option("adaptation_off", null, "Don't adapt operator sizes"),
                        new Arguments.RealOption("adaptation_target", null, 0.0, 1.0, "Target acceptance rate for adaptive operators (default 0.234)"),
                        new Arguments.LongOption("tests", null, "The number of full evaluation tests to perform (default 1000)"),
                        new Arguments.RealOption("threshold", null, 0.0, Double.MAX_VALUE, "Full evaluation test threshold (default 0.1)"),
                        new Arguments.Option(OperatorSchedule.SHOW_OPERATORS, "op", "Print transition kernel performance to file"),

                        new Arguments.Section("Site patterns"),
                        new Arguments.StringOption("pattern_compression", "pc", new String[]{"off", "unique", "ambiguous_constant", "ambiguous_all"},
                                false, "Site pattern compression mode - unique | ambiguous_constant | ambiguous_all (default unique)"),
                        new Arguments.RealOption("ambiguous_threshold", "at", 0.0, 1.0, "Maximum proportion of ambiguous characters to allow compression (default 0.25)"),

                        new Arguments.Section("BEAGLE"),
                        new Arguments.Option("beagle", "b", "Use BEAGLE library if available (default on)"),
                        new Arguments.Option("beagle_info", "bi", "BEAGLE: show information on available resources"),
                        new Arguments.Option("beagle_auto", "ba", "BEAGLE: automatically select fastest resource for analysis"),
                        new Arguments.StringOption("beagle_order", "bo", "order", "BEAGLE: set order of resource use"),
                        new Arguments.IntegerOption("beagle_instances", null, "BEAGLE: divide site patterns amongst instances"),
                        new Arguments.StringOption("beagle_multipartition", "bm", new String[]{"auto", "on", "off"},
                                false, "BEAGLE: use multipartition extensions if available (default auto)"),
                        new Arguments.Option("beagle_CPU", "bc", "BEAGLE: use CPU instance"),
                        new Arguments.Option("beagle_GPU", "bg", "BEAGLE: use GPU instance if available"),
                        new Arguments.Option("beagle_SSE", null, "BEAGLE: use SSE extensions if available"),
                        new Arguments.Option("beagle_tensor_core", null, "BEAGLE: use tensor cores on GPU if available"),
                        new Arguments.Option("beagle_SSE_off", null, "BEAGLE: turn off use of SSE extensions"),
                        new Arguments.Option("beagle_threading_off", null, "BEAGLE: turn off multi-threading for a CPU instance"),
                        new Arguments.StringOption("beagle_threading", null, new String[]{"none", "cpp", "openmp"}, false, "BEAGLE: specify threading implementation to use"),
                        new Arguments.IntegerOption("beagle_threads", "bt", 0, Integer.MAX_VALUE, "BEAGLE: manually set number of threads per CPU instance (default auto)"),
                        new Arguments.Option("beagle_basta_threading_off", null, "BEAGLE-BIT: turn off multi-threading for a CPU instance"),
                        new Arguments.IntegerOption("beagle_basta_threads", null, 0, Integer.MAX_VALUE, "BEAGLE-BIT: manually set number of threads per CPU instance (default auto)"),
                        new Arguments.Option("beagle_cuda", null, "BEAGLE: use CUDA parallization if available"),
                        new Arguments.Option("beagle_opencl", null, "BEAGLE: use OpenCL parallization if available"),
                        new Arguments.Option("beagle_single", null, "BEAGLE: use single precision if available"),
                        new Arguments.Option("beagle_double", null, "BEAGLE: use double precision if available"),
                        new Arguments.Option("beagle_async", null, "BEAGLE: use asynchronous kernels if available"),
                        new Arguments.Option("beagle_low_memory", null, "BEAGLE: ignored, kept for old command lines (no native BEAGLE has low-memory pre-order kernels)"),
                        new Arguments.StringOption("beagle_extra_buffer_count", null, "buffer_count", "BEAGLE: reserve extra transition matrix buffers for convolutions"),
                        new Arguments.StringOption("beagle_scaling", "bs", new String[]{"default", "dynamic", "delayed", "always", "none"},
                                false, "BEAGLE: specify scaling scheme to use"),
                        new Arguments.Option("beagle_delay_scaling_off", null, "BEAGLE: don't wait until underflow for scaling option"),
                        new Arguments.LongOption("beagle_rescale", null, "BEAGLE: frequency of rescaling (dynamic scaling only)"),

                        new Arguments.Section("Multiple chains"),
                        new Arguments.IntegerOption("chains", null, 1, Integer.MAX_VALUE, "number of independent chains to run (default 1)"),
                        new Arguments.IntegerOption("chain_threads", null, 1, Integer.MAX_VALUE, "how many chains compute at once, counting every chain in the run: the independent chains times the chains in each tempering set (default: all of them, up to one per processor). With fewer than there are chains, the chains take turns"),
                        new Arguments.StringOption("thread_scheme", null, new String[]{"serial", "split", "auto"}, false,
                                "how each chain uses its threads: likelihoods one after another (serial), in parallel (split) or chosen from the data (auto, the default with several chains)"),
                        new Arguments.Option("convergence", null, "Show convergence diagnostics (max R-hat, min ESS) in the screen log of a single chain (they are always shown for multiple chains)"),
                        new Arguments.IntegerOption("convergence_every", null, 0, Integer.MAX_VALUE, "0 for no convergence diagnostics of multiple chains (they are shown with each line of the screen log)"),

                        new Arguments.Section("Tempered MCMC"),
                        new Arguments.IntegerOption("mc3_chains", null, 1, Integer.MAX_VALUE, "number of chains in each parallel tempering set (1 cold plus heated chains). Each of them counts towards --chain_threads"),
                        new Arguments.RealOption("mc3_delta", null, 0.0, Double.MAX_VALUE, "temperature increment parameter"),
                        new Arguments.RealArrayOption("mc3_temperatures", null, -1, "a comma-separated list of the hot chain temperatures"),
                        new Arguments.IntegerOption("mc3_swap", null, 1, Integer.MAX_VALUE, "frequency at which chains temperatures will be swapped"),
                        new Arguments.StringOption("mc3_scheme", null, "NAME", "Specify parallel tempering swap scheme"),

                        new Arguments.Section("Checkpointing"),
                        new Arguments.StringOption("load_state", null, "FILENAME", "Specify a filename to load a saved state from"),
                        new Arguments.StringOption("save_stem", null, "FILENAME", "Specify a stem for the filenames to save states to"),
                        new Arguments.LongOption("save_at", null, "Specify a state at which to save a state file"),
                        new Arguments.StringOption("save_time", null, "HH:mm:ss", "Specify a length of time after which to save a state file"),
                        new Arguments.LongOption("save_every", null, "Specify a frequency to save the state file"),
                        new Arguments.StringOption("save_state", null, "FILENAME", "Specify a filename to save state to"),
                        new Arguments.Option("full_checkpoint_precision", null, "Use hex-encoded doubles in checkpoint files"),
                        new Arguments.Option("force_resume", null, "Force resuming from a saved state"),
                        new Arguments.Option("append", null, "When loading a saved state, append to the existing log files (the default is to write new files)"),
                        new Arguments.Option("force_append", null, "As --append, first removing any states logged after the saved state"),
                        new Arguments.LongOption("checkpoint_seed", null, "Seed specified for checkpoint restart"),

                        new Arguments.Section("Citations and plugins"),
                        new Arguments.StringOption("citations_file", null, "FILENAME", "Specify a filename to write a citation list to"),
                        new Arguments.Option("citations_off", null, "Turn off writing citations to file"),
                        new Arguments.StringOption("plugins_dir",null,  "FILENAME", "Specify a directory to load plugins from, multiple can be separated with ':' "),

                        new Arguments.Section("Information"),
                        new Arguments.Option("version", "v", "Print the version and credits and stop"),
                        new Arguments.Option("help", "h", "Print this information and stop"),
                });

        int argumentCount = 0;

        StringBuilder commandLine = new StringBuilder();
        for (int i = 0; i < args.length; i++) {
            if (i > 0) {
                commandLine.append(" ");
            }
            commandLine.append(args[i]);
        }
        System.setProperty("command_line", commandLine.toString());

        try {
            argumentCount = arguments.parseArguments(args);
        } catch (Arguments.ArgumentException ae) {
            System.out.println();
            System.out.println(ae.getMessage());
            System.out.println();
            printUsage(arguments);
            System.exit(1);
        }

        if (arguments.hasOption("version")) {
            printTitle();
        }

        if (arguments.hasOption("help")) {
            printUsage(arguments);
        }

        if (arguments.hasOption("version") || arguments.hasOption("help")) {
            System.exit(0);
        }

        List<String> additionalParsers = new ArrayList<String>();

        final boolean verbose = arguments.hasOption("verbose");
        if (verbose) {
            System.setProperty("verbose_output", Boolean.toString(true));
        }

        final boolean warnings = arguments.hasOption("warnings"); // if dev, then auto turn on, otherwise default to turn off
        if (warnings) {
            System.setProperty("show_warnings", Boolean.toString(true));
        }

        if (arguments.hasOption("ignore_versions")) {
            System.setProperty("ignore.versions", Boolean.toString(true));
        }

        final boolean strictXML = arguments.hasOption("strict");
        final boolean working = arguments.hasOption("working");
        String fileNamePrefix = null;
        boolean allowOverwrite = arguments.hasOption("overwrite");

        long seed = MathUtils.getSeed();
        boolean useJava = false;

        int threadCount = -1;

        boolean usingSMC = false;

        RunConfiguration runConfiguration = RunConfiguration.singleChain();

        if (arguments.hasOption("particles")) {
            System.setProperty("smc.particle_folder", arguments.getStringOption("particles"));
            usingSMC = true;

            System.setProperty("mcmc.evaluation.count", Long.toString(0));
        }

        // smc option is always run without GUI.
        final boolean window = !usingSMC && arguments.hasOption("window");
        final boolean options = !usingSMC && (arguments.hasOption("options") || (argumentCount == 0));

        if (!usingSMC) {
            if (arguments.hasOption("tests")) {
                long fullEvaluationCount = arguments.getLongOption("tests");
                System.setProperty("mcmc.evaluation.count", Long.toString(fullEvaluationCount));
            }

            if (arguments.hasOption("threshold")) {
                double fullEvaluationThreshold = arguments.getRealOption("threshold");
                System.setProperty("mcmc.evaluation.threshold", Double.toString(fullEvaluationThreshold));
            }

            if (arguments.hasOption("java")) {
                useJava = true;
            }

            if (arguments.hasOption("prefix")) {
                fileNamePrefix = arguments.getStringOption("prefix");
            }

            if (arguments.hasOption("output")) {
                File outputDirectory = new File(arguments.getStringOption("output")).getAbsoluteFile();
                try {
                    OutputFileHelper.validateOutputDirectory(outputDirectory);
                } catch (IOException ioe) {
                    System.err.println(ioe.getMessage());
                    System.err.println();
                    printUsage(arguments);
                    System.exit(1);
                }
                System.setProperty(OutputFileHelper.OUTPUT_DIR_PROPERTY, outputDirectory.getPath());
            }

            // ============= Evaluation approximations =============

            if (arguments.hasOption("pattern_compression")) {
                System.setProperty("patterns.compression", arguments.getStringOption("pattern_compression").toLowerCase());
            }
            if (arguments.hasOption("ambiguous_threshold")) {
                System.setProperty("patterns.threshold", String.valueOf(arguments.getRealOption("ambiguous_threshold")));
            }

            // ============= MC^3 settings =============

            try {
                runConfiguration = RunConfiguration.fromArguments(arguments);
            } catch (IllegalArgumentException iae) {
                System.err.println(iae.getMessage());
                System.err.println();
                printUsage(arguments);
                System.exit(1);
            }
        }

        // ============= BEAGLE settings =============
        long beagleFlags = 0;

        boolean beagleShowInfo = arguments.hasOption("beagle_info");

        // if any beagle flag is specified then use beagle...
        //final boolean useBeagle = true;

        if (arguments.hasOption("beagle_auto")) {
            System.setProperty("beagle.resource.auto", Boolean.TRUE.toString());
        }
        if (arguments.hasOption("beagle_CPU")) {
            beagleFlags |= BeagleFlag.PROCESSOR_CPU.getMask();
        }
        if (arguments.hasOption("beagle_GPU")) {
            beagleFlags |= BeagleFlag.PROCESSOR_GPU.getMask();
        }
        if(arguments.hasOption("beagle_tensor_core")) {
            beagleFlags |= BeagleFlag.VECTOR_TENSOR.getMask();
        }
        if (arguments.hasOption("beagle_cuda")) {
            beagleFlags |= BeagleFlag.FRAMEWORK_CUDA.getMask();
        }
        if (arguments.hasOption("beagle_opencl")) {
            beagleFlags |= BeagleFlag.FRAMEWORK_OPENCL.getMask();
        }
        if (arguments.hasOption("beagle_CPU") || arguments.hasOption("beagle_GPU")
                || arguments.hasOption("beagle_cuda") || arguments.hasOption("beagle_opencl")) {
            System.setProperty("beagle.resource.asked", Boolean.TRUE.toString());
        }
        if (!arguments.hasOption("beagle_SSE_off")) {
            beagleFlags |= BeagleFlag.VECTOR_SSE.getMask();
        } else {
            beagleFlags |= BeagleFlag.VECTOR_NONE.getMask();
        }
        if (arguments.hasOption("beagle_thread_count")) {
            System.setProperty("beagle.thread.count", Integer.toString(arguments.getIntegerOption("beagle_thread_count")));
        }
        if (arguments.hasOption("beagle_threads")) {
            System.setProperty("beagle.thread.count", Integer.toString(arguments.getIntegerOption("beagle_threads")));
        }
        if (arguments.hasOption("beagle_threading_off")) {
            System.setProperty("beagle.thread.count", Integer.toString(1));
        }
        if (arguments.hasOption("beagle_threading")) {
            System.setProperty("beagle.threading.type", arguments.getStringOption("beagle_threading"));
        }
        if (arguments.hasOption("beagle_basta_threading_off")) {
            System.setProperty("beagle.basta.thread.count", Integer.toString(1));
        }
        if (arguments.hasOption("beagle_basta_threads")) {
            System.setProperty("beagle.basta.thread.count", Integer.toString(arguments.getIntegerOption("beagle_basta_threads")));
        }
        if (arguments.hasOption("beagle_single")) {
            beagleFlags |= BeagleFlag.PRECISION_SINGLE.getMask();
        } else {
            beagleFlags |= BeagleFlag.PRECISION_DOUBLE.getMask();
        }
        if (arguments.hasOption("beagle_async")) {
            beagleFlags |= BeagleFlag.COMPUTATION_ASYNCH.getMask();
        }

        if (arguments.hasOption("beagle_low_memory")) {
            // no native BEAGLE (4.0.x to 4.2.x) defines this flag's bit, so it would only be an unknown preference bit
            System.err.println("Warning: --beagle_low_memory is ignored: no native BEAGLE has low-memory pre-order kernels");
            System.err.println();
        }

        if (arguments.hasOption("beagle_order")) {
            System.setProperty("beagle.resource.order", arguments.getStringOption("beagle_order"));
        }

        // these override what the XML file says, so that a file can be run short, or sampled more or
        // less often, without being edited
        if (arguments.hasOption("chain_length")) {
            System.setProperty(RuntimeOverrides.CHAIN_LENGTH_PROPERTY,
                    Long.toString(arguments.getLongOption("chain_length")));
        }

        if (arguments.hasOption("log_every")) {
            System.setProperty(RuntimeOverrides.LOG_EVERY_PROPERTY,
                    Long.toString(arguments.getLongOption("log_every")));
        }

        if (arguments.hasOption("beagle_instances")) {
            System.setProperty("beagle.instance.count", Integer.toString(arguments.getIntegerOption("beagle_instances")));
        }

        if (arguments.hasOption("beagle_scaling")) {
            System.setProperty("beagle.scaling", arguments.getStringOption("beagle_scaling"));
        }

        if (arguments.hasOption("beagle_delay_scaling_off")) {
            System.setProperty("beagle.delay.scaling", Boolean.FALSE.toString());
        }

        if (arguments.hasOption("beagle_rescale")) {
            System.setProperty("beagle.rescale", Long.toString(arguments.getLongOption("beagle_rescale")));
        }

        if (arguments.hasOption("beagle_multipartition")) {
            // attempt to force the use/non-use of the multipartition extensions, otherwise auto
            if (arguments.getStringOption("beagle_multipartition").toLowerCase().equals("on")) {
                System.setProperty("beagle.multipartition.extensions", Boolean.TRUE.toString());
            } else if (arguments.getStringOption("beagle_multipartition").toLowerCase().equals("off")) {
                System.setProperty("beagle.multipartition.extensions", Boolean.FALSE.toString());
            }
        }

        if (arguments.hasOption("beagle_extra_buffer_count")) {
            System.setProperty("beagle.extra.buffer.count", arguments.getStringOption("beagle_extra_buffer_count"));
        }

        // ============= Other settings =============
        if (arguments.hasOption("threads")) {
            // threadCount defaults to -1 unless the user specifies an option
            threadCount = arguments.getIntegerOption("threads");
            if (threadCount < 0) {
                printTitle();
                System.err.println("The the number of threads should be >= 0");
                System.exit(1);
            }
        }

        if (arguments.hasOption("fail_threads")) {

            Thread.UncaughtExceptionHandler handler = new Thread.UncaughtExceptionHandler() {
                @Override
                public void uncaughtException(Thread t, Throwable e) {
                    System.err.println("Error in thread " + t.getName() + ": ");
                    e.printStackTrace();
                    System.exit(-1);
                }
            };

            Thread.setDefaultUncaughtExceptionHandler(handler);
        }

        if (arguments.hasOption("seed")) {
            seed = arguments.getLongOption("seed");
            if (seed <= 0) {
                printTitle();
                System.err.println("The random number seed should be > 0");
                System.exit(1);
            }
        }

        if (arguments.hasOption("adaptation_off")) {
            System.setProperty("mcmc.use_adaptation", Boolean.FALSE.toString());
        }
        if (arguments.hasOption("adaptation_target")) {
            System.setProperty("adaptation_target",
                    Double.toString(arguments.getRealOption("mcmc.adaptation_target")));
        }
        if (arguments.hasOption("plugins_dir")) {
            System.setProperty("beast.plugins.dir",
                     arguments.getStringOption("plugins_dir")+":"+System.getProperty("beast.plugins.dir"));
        }

        if (arguments.hasOption("citations_off")) {
            System.setProperty("output_citations", Boolean.FALSE.toString());
        } else {
            System.setProperty("output_citations", Boolean.TRUE.toString());
        }

        if (arguments.hasOption(OperatorSchedule.SHOW_OPERATORS)) {
            System.setProperty(OperatorSchedule.SHOW_OPERATORS, Boolean.TRUE.toString());
        }

        if (!usingSMC) {
            // ignore these other options

            if (arguments.hasOption("load_state")) {
                String stateFile = arguments.getStringOption("load_state");
                System.setProperty(BeastCheckpointer.LOAD_STATE_FILE, stateFile);
            }

            if (arguments.hasOption("save_at")) {
                long saveAt = arguments.getLongOption("save_at");
                System.setProperty(BeastCheckpointer.SAVE_STATE_AT, Long.toString(saveAt));
            }

            if (arguments.hasOption("save_time")) {
                String saveTime = arguments.getStringOption("save_time");
                System.setProperty(BeastCheckpointer.SAVE_STATE_TIME, saveTime);
            }

            if (arguments.hasOption("save_every")) {
                long saveEvery = arguments.getLongOption("save_every");
                System.setProperty(BeastCheckpointer.SAVE_STATE_EVERY, Long.toString(saveEvery));
            }

            if (arguments.hasOption("save_state")) {
                String stateFile = arguments.getStringOption("save_state");
                System.setProperty(BeastCheckpointer.SAVE_STATE_FILE, resolveOutputPath(stateFile));
            }

            if (arguments.hasOption("save_stem")) {
                String stemName = arguments.getStringOption("save_stem");
                System.setProperty(BeastCheckpointer.SAVE_STEM, resolveOutputPath(stemName));
            }

            if (arguments.hasOption("full_checkpoint_precision")) {
                System.setProperty(BeastCheckpointer.FULL_CHECKPOINT_PRECISION, "true");
            }

            if (arguments.hasOption("force_resume")) {
                System.setProperty("force.resume", Boolean.TRUE.toString());
            }

            if (arguments.hasOption("append") || arguments.hasOption("force_append")) {
                if (!arguments.hasOption("load_state")) {
                    System.err.println("The --append and --force_append options need a saved state to resume from (--load_state)");
                    System.err.println();
                    printUsage(arguments);
                    System.exit(1);
                }
                System.setProperty(XMLParser.LOG_APPEND, Boolean.TRUE.toString());
                if (arguments.hasOption("force_append")) {
                    System.setProperty(XMLParser.LOG_APPEND_FORCE, Boolean.TRUE.toString());
                }
            }

            if (arguments.hasOption("checkpoint_seed")) {
                long checkpointSeed = arguments.getLongOption("checkpoint_seed");
                System.setProperty(BeastCheckpointer.CHECKPOINT_SEED, Long.toString(checkpointSeed));
            }

            if (arguments.hasOption("citations_file")) {
                String citationsFile = arguments.getStringOption("citations_file");
                System.setProperty("citations.filename", citationsFile);
            }

        }

        int maxErrorCount = 0;
        if (arguments.hasOption("errors")) {
            maxErrorCount = arguments.getIntegerOption("errors");
            if (maxErrorCount < 0) {
                maxErrorCount = 0;
            }
        }

        BeastConsoleApp consoleApp = null;

        // don't include the pre-release commit in the window title bar
        String nameString = "BEAST X v" + version.getVersion();

        if (window || options) {
            // the menu bar at the top of the screen, and the application's name in it when run from a jar
            System.setProperty("apple.laf.useScreenMenuBar", "true");
            System.setProperty("apple.awt.application.name", "BEAST");
        }

        // the about box, laid out as BEAUti's: the icon beside the title, then this below
        final String aboutTitle = "BEAST X";
        final String aboutString = "<html>" +
                "<div style=\"font-family:sans-serif; " +
                "background-color: " + BeastConsoleApp.backgroundColor + "; color: " + BeastConsoleApp.foregroundColor + ";" +
                "\">" +
                "<center>" +
                "<div style=\"font-size:13\"><p>Bayesian Evolutionary Analysis Sampling Trees<br>" +
                "Version " + version.getVersionString() + ", " + version.getDateString() + "</p>" +
                "<hr><div style=\"font-size:11;\">" +
                version.getHTMLCredits() +
                "</div></center></div></html>";

        if (window) {
            javax.swing.Icon fullIcon = IconUtils.getIcon(BeastMain.class, "images/beast.png");
            javax.swing.Icon icon = IconUtils.resize(fullIcon, 128, 128);

            consoleApp = new BeastConsoleApp(nameString, aboutTitle, aboutString,  icon);
            consoleApp.initialize();
            if (OSType.isMac()) {
                // the application menu and Dock icon (jam's own adapter needs com.apple.eawt)
                MacDesktopIntegration.register(consoleApp, fullIcon);
            }

        }

        printTitle();

        File inputFile = null;

        if (options && !beagleShowInfo) {

            String titleString = "<html>" +
                    "<div style=\"font-family: HelveticaNeue-Light, Helvetica, Arial, sans-serif\">" +
                    "<div style=\"font-family: HelveticaNeue-Thin; font-weight: 80; font-size: 42px\">BEAST X</div>" +
                    "<div style=\"font-weight: 200; font-size: 11px\">Bayesian Evolutionary Analysis Sampling Trees</div>" +
                    "<div style=\"font-weight: 300; font-size: 10px\">Version " + version.getVersionString() + ", " + version.getDateString() + "</div>" +
                    "<div style=\"font-weight: 300; font-size: 10px\"><a href=\"" + version.getBuildString() + "\">" +
                    version.getBuildString() + "</a></div>" +
                    "</div></html>";
            final javax.swing.Icon icon = IconUtils.resize(IconUtils.getIcon(BeastMain.class, "images/beast.png"), 128, 128);

            if (OSType.isMac() && !window) {
                // About and the Dock icon for the dialog alone (with a window the console application has them)
                final javax.swing.Icon fullIcon = IconUtils.getIcon(BeastMain.class, "images/beast.png");
                MacDesktopIntegration.registerAbout(new Runnable() {
                    public void run() {
                        new SimpleAboutDialog(aboutTitle, aboutString, fullIcon, Color.decode(BeastConsoleApp.backgroundColor),
                                Color.decode(BeastConsoleApp.foregroundColor)).setVisible(true);
                    }
                }, fullIcon);
            }

            BeastDialog dialog = new BeastDialog(new JFrame(), titleString, icon);

            dialog.setAllowOverwrite(allowOverwrite);
            dialog.setSeed(seed);

            if (System.getProperty(OutputFileHelper.OUTPUT_DIR_PROPERTY) != null) {
                dialog.setOutputDirectory(new File(System.getProperty(OutputFileHelper.OUTPUT_DIR_PROPERTY)));
            }

            //dialog.setUseBeagle(useBeagle);

            if (BeagleFlag.PROCESSOR_GPU.isSet(beagleFlags)) {
                dialog.setPreferBeagleGPU();
            }

            dialog.setPreferBeagleSSE(BeagleFlag.VECTOR_SSE.isSet(beagleFlags));

            if (BeagleFlag.PRECISION_SINGLE.isSet(beagleFlags)) {
                dialog.setPreferBeagleSingle();
            }

            if (!dialog.showDialog(nameString)) {
                // Quit was pressed or the dialog was closed: the hidden dialog windows would
                // otherwise keep the application alive after main returns
                System.exit(0);
            }

            if (dialog.allowOverwrite()) {
                allowOverwrite = true;
            }

            seed = dialog.getSeed();
            threadCount = dialog.getThreadPoolSize();

            beagleShowInfo = dialog.showBeagleInfo();
            if (dialog.preferBeagleCPU()) {
                beagleFlags |= BeagleFlag.PROCESSOR_CPU.getMask();
            }
            if (dialog.preferBeagleSSE()) {
                beagleFlags |= BeagleFlag.VECTOR_SSE.getMask();
            } else {
                beagleFlags &= ~BeagleFlag.VECTOR_SSE.getMask();
            }
            if (dialog.preferBeagleGPU()) {
                beagleFlags |= BeagleFlag.PROCESSOR_GPU.getMask();
            }
            if (dialog.preferBeagleDouble()) {
                beagleFlags |= BeagleFlag.PRECISION_DOUBLE.getMask();
            }
            if (dialog.preferBeagleSingle()) {
                beagleFlags |= BeagleFlag.PRECISION_SINGLE.getMask();
            }
            System.setProperty("beagle.scaling", dialog.scalingScheme());

            File outputDirectory = dialog.getOutputDirectory();
            if (outputDirectory != null) {
                // the dialog has already checked that the folder exists and is writable
                System.setProperty(OutputFileHelper.OUTPUT_DIR_PROPERTY, outputDirectory.getPath());
            } else {
                System.clearProperty(OutputFileHelper.OUTPUT_DIR_PROPERTY);
            }

            inputFile = dialog.getInputFile();
            if (!beagleShowInfo && inputFile == null) {
                System.err.println("No input file specified");
                System.exit(1);
            }

        }

        BeagleInfo.printVersionInformation();

        int[] versionNumbers = BeagleInfo.getVersionNumbers();
        if (versionNumbers.length != 0 && versionNumbers[0] < 4) {
            System.err.println("BEAST v" + BeastVersion.INSTANCE.getVersion() + " requires BEAGLE v4.0 or later.\n" +
                    "Please install or upgrade to the latest BEAGLE from https://beagle-dev.github.io/");
            throw new RuntimeException("Terminate");
        }

        if (beagleShowInfo) {
            BeagleInfo.printResourceList();
            return;
        }

        if (inputFile == null) {

            String[] args2 = arguments.getLeftoverArguments();

            if (args2.length > 1) {
                System.err.println("Unknown option: " + args2[1]);
                System.err.println();
                printUsage(arguments);
                return;
            }

            String inputFileName = null;

            if (args2.length > 0) {
                inputFileName = args2[0];
                inputFile = new File(inputFileName);
            }

            if (inputFileName == null) {
                // No input file name was given so throw up a dialog box...
                inputFile = Utils.getLoadFile("BEAST X " + version.getVersionString() + " - Select XML input file");
            }
        }

        if (inputFile != null && inputFile.getParent() != null && (working || options)) {
            System.setProperty("user.dir", inputFile.getParent());
        }

        if (window) {
            if (inputFile == null) {
                consoleApp.setTitle("null");
            } else {
                consoleApp.setTitle(inputFile.getName());
            }
        }

        if (useJava) {
            System.setProperty("java.only", "true");
        }

        if (fileNamePrefix != null && fileNamePrefix.trim().length() > 0) {
            System.setProperty("file.name.prefix", fileNamePrefix.trim());
        }

        if (allowOverwrite) {
            System.setProperty("log.allow.overwrite", "true");
        }

        additionalParsers.add("beagle");

        if (beagleFlags != 0) {
            System.setProperty("beagle.preferred.flags", Long.toString(beagleFlags));

        }

        // The threading scheme decides how each chain uses its share of the processors. It is
        // used by default with several chains; a single chain keeps BEAST's usual threading
        // unless a scheme is asked for.
        ThreadingScheme.Type schemeType = runConfiguration.getThreadingScheme();
        if (schemeType == null && !runConfiguration.isSingleChain()) {
            schemeType = ThreadingScheme.Type.AUTO;
        }
        if (schemeType != null) {
            int threadBudget = (runConfiguration.isSingleChain() ?
                    Runtime.getRuntime().availableProcessors() : runConfiguration.getThreadsPerChain());
            boolean fixedLikelihoodThreads = threadCount >= 0;
            boolean fixedBeagleThreads = System.getProperty("beagle.thread.count") != null;
            if (!fixedLikelihoodThreads) {
                // no pools while the models are built: the scheme sets them when each chain starts
                threadCount = 0;
            }
            if (!fixedBeagleThreads) {
                // create the BEAGLE CPU instances with threading on so the scheme can set the count
                System.setProperty("beagle.thread.count", Integer.toString(threadBudget));
            }
            MCMC.setChainPreparer(new ThreadingScheme(schemeType, threadBudget,
                    fixedLikelihoodThreads, fixedBeagleThreads));
        }

        if (threadCount >= 0) {
            System.setProperty("thread.count", String.valueOf(threadCount));
        }

        MathUtils.setSeed(seed);

        System.out.println("Random number seed: " + seed);

        try {
            new BeastMain(inputFile, consoleApp, maxErrorCount, verbose, warnings, strictXML, additionalParsers,
                    runConfiguration);
        } catch (RuntimeException rte) {
            // The stack trace here is not useful
//            rte.printStackTrace(System.err);
            if (window) {
                System.out.println();
                System.out.println("BEAST X has terminated with an error. Please select QUIT from the menu.");
                // logger.severe will throw a RTE but we want to keep the console visible
            } else {
                System.out.flush();
                System.err.flush();
                System.exit(1);
            }
        }

        if (!window) {
            // all the chains have finished by the time BeastMain returns
            System.exit(0);
        }
    }
}


