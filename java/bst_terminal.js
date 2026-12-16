// BST_TERMINAL: Embedded terminal for the Brainstorm "Assistant" tab (see bst_assistant.m and panel_assistant.m)
//
// Executed by the Nashorn script engine included in the Java 8 of Matlab, with a class loader that contains only
// the terminal libraries (JediTerm + pty4j). This separation is needed because:
//  - Matlab loads an old version of JNA on its static Java class path, which is not compatible with pty4j
//  - Matlab cannot manipulate Java objects created from a separate class loader: these objects must stay in this script
// The functions called from Matlab only return strings and standard Swing components.
// They return 'ERROR: ...' instead of throwing exceptions, because Matlab cannot display the script exceptions.

// This function is part of the Brainstorm software:
// https://neuroimage.usc.edu/brainstorm
//
// Copyright (c) University of Southern California & McGill University
// This software is distributed under the terms of the GNU General Public License
// as published by the Free Software Foundation. Further details on the GPLv3
// license can be found at http://www.gnu.org/copyleft/gpl.html.

var JInteger   = Java.type('java.lang.Integer'),
    JString    = Java.type('java.lang.String'),
    Font       = Java.type('java.awt.Font'),
    SwingUtils = Java.type('javax.swing.SwingUtilities'),
    UTF8       = Java.type('java.nio.charset.StandardCharsets').UTF_8,
    Connector  = Java.type('com.jediterm.pty.PtyProcessTtyConnector');

var proc = null, widget = null;

// Codes sent by recent command line tools (keyboard protocols, version query), that JediTerm displays as text
var reUnsupported = Java.type('java.util.regex.Pattern').compile('\\x1b\\[(?:[<=>][0-9;:]*[umq]|\\?u)');
// Beginning of one of these codes, at the end of a block of text
var rePartial     = Java.type('java.util.regex.Pattern').compile('\\x1b(?:\\[(?:[<=>][0-9;:]*|\\?)?)?$');

// Run a function in the Swing thread, and wait for the result
function onSwing(fcn) {
    if (SwingUtils.isEventDispatchThread()) {
        return fcn();
    }
    var res = null, err = null;
    SwingUtils.invokeAndWait(function () { try { res = fcn(); } catch (e) { err = e; } });
    if (err !== null) {
        throw err;
    }
    return res;
}

// Return error messages as strings
function safe(fcn) {
    try {
        return fcn();
    } catch (e) {
        return 'ERROR: ' + e;
    }
}

// First available monospaced font able to display the symbols used by the command line tools
function selectFont(fontSize) {
    var names = ['Cascadia Mono', 'DejaVu Sans Mono', 'Menlo', 'Consolas', 'Monospaced'], symbols = '❯▛▘⏵●─';
    for (var i = 0; i < names.length; i++) {
        var font = new Font(names[i], Font.PLAIN, fontSize);
        if ((font.getFamily() == names[i]) && (font.canDisplayUpTo(symbols) == -1)) {
            return font;
        }
    }
    return new Font('Monospaced', Font.PLAIN, fontSize);
}

// Create the terminal: returns a JPanel
function create(fontSize) {
    return safe(function () {
        var LogManager = Java.type('org.apache.log4j.LogManager');
        LogManager.getRootLogger().setLevel(Java.type('org.apache.log4j.Level').OFF);
        var Settings = Java.extend(Java.type('com.jediterm.terminal.ui.settings.DefaultSettingsProvider'));
        var font = selectFont(fontSize);
        return onSwing(function () {
            var BorderLayout = Java.type('java.awt.BorderLayout');
            widget = new (Java.type('com.jediterm.terminal.ui.JediTermWidget'))(new Settings({
                getTerminalFont:     function () { return font; },
                getTerminalFontSize: function () { return fontSize; }
            }));
            var panel = new (Java.type('javax.swing.JPanel'))(new BorderLayout());
            panel.add(widget, BorderLayout.CENTER);
            return panel;
        });
    });
}

// Remove the unsupported codes from the output of the process
function createConnector(p) {
    var carry = '', con = null;
    con = new (Java.extend(Connector, {
        read: function (buf, offset, len) {
            while (true) {
                var n = Java.super(con).read(buf, offset, len - carry.length);
                if (n <= 0) {
                    return n;
                }
                var txt = new JString(buf, offset, n);
                // Regular text: leave the buffer untouched
                if ((carry.length == 0) && (txt.indexOf('\x1b') < 0)) {
                    return n;
                }
                txt = '' + reUnsupported.matcher(carry + txt).replaceAll('');
                // Keep the incomplete codes for the next call
                carry = '';
                var m = rePartial.matcher(txt);
                if (m.find() && (txt.length - m.start() < 32)) {
                    carry = txt.substring(m.start());
                    txt = txt.substring(0, m.start());
                }
                if (txt.length > 0) {
                    new JString(txt).getChars(0, txt.length, buf, offset);
                    return new JInteger(txt.length);
                }
            }
        }
    }))(p, UTF8);
    return con;
}

// Start a process in the terminal. Call after the panel is displayed, so that the process starts with the correct size
//  - cmdLine : Program and arguments, one per line
//  - workDir : Working directory
//  - addPath : Folder to add to the system path of the process
//  - addEnv  : Environment variables to add, one NAME=VALUE per line
//  - jButtonExit : JButton clicked when the process stops
function launch(cmdLine, workDir, addPath, addEnv, jButtonExit) {
    return safe(function () {
        // Environment variables
        var env = new java.util.HashMap(java.lang.System.getenv()), pathKey = 'PATH', keys = env.keySet().toArray();
        for (var i = 0; i < keys.length; i++) {
            if (keys[i].toUpperCase() == 'PATH') {
                pathKey = keys[i];
            }
        }
        env.put(pathKey, addPath + java.io.File.pathSeparator + (env.get(pathKey) || ''));
        env.put('TERM', 'xterm-256color');
        env.put('COLORTERM', 'truecolor');
        // If Matlab was started by Claude Code: do not consider this as a nested session
        env.remove('CLAUDECODE');
        env.remove('CLAUDE_CODE_ENTRYPOINT');
        addEnv.split('\n').forEach(function (line) {
            var iEqual = line.indexOf('=');
            if (iEqual > 0) {
                env.put(line.substring(0, iEqual), line.substring(iEqual + 1));
            }
        });
        // Initial size of the terminal
        var dim = onSwing(function () { return widget.getTerminalPanel().getTerminalSizeFromComponent(); });
        var nCols = (dim && dim.width  > 10) ? dim.width  : 80;
        var nRows = (dim && dim.height > 5)  ? dim.height : 24;
        // Start process
        var p = new (Java.type('com.pty4j.PtyProcessBuilder'))()
            .setCommand(Java.to(cmdLine.split('\n'), 'java.lang.String[]'))
            .setEnvironment(env).setDirectory(workDir).setUseWinConPty(true)
            .setInitialColumns(new JInteger(nCols)).setInitialRows(new JInteger(nRows)).start();
        proc = p;
        onSwing(function () {
            widget.setTtyConnector(createConnector(p));
            widget.start();
            widget.requestFocusInWindow();
        });
        // Wait for the end of the process
        var thread = new java.lang.Thread(function () {
            p.waitFor();
            SwingUtils.invokeLater(function () { jButtonExit.doClick(); });
        });
        thread.setDaemon(true);
        thread.start();
        return '';
    });
}

function isRunning() {
    return ((proc !== null) && proc.isAlive()) ? '1' : '0';
}

// Process ID
function getPid() {
    return (proc === null) ? '' : ('' + proc.pid());
}

// Text currently displayed
function getScreen() {
    return safe(function () { return '' + widget.getTerminalTextBuffer().getScreenLines(); });
}

// Send text to the process
function send(txt) {
    return safe(function () { widget.getTtyConnector().write(new JString(txt)); return ''; });
}

// Stop the process and close the terminal
function stop() {
    return safe(function () {
        if ((proc !== null) && proc.isAlive()) {
            proc.destroy();
        }
        if (widget !== null) {
            onSwing(function () { widget.close(); });
        }
        return '';
    });
}
