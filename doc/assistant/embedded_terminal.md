# Embedded terminal of the Assistant tab: required libraries

This page explains which libraries are needed to display the assistant (Claude Code or Codex) inside the Brainstorm window, why they are needed, where they are installed, and whether they could be distributed with Brainstorm.

**You do not need any of these libraries for the Chat view**, which is the default. They are used only by the Terminal view.

## Summary

- The embedded terminal needs **10 Java libraries (`.jar` files), 8.4 MB in total**.
- They are **not included** in Brainstorm. The first time you open the **Terminal** view in the Assistant tab, Brainstorm asks for your permission, then downloads them.
- They are saved in your Brainstorm user folder: `<home>/.brainstorm/assistant_terminal/`. No administrator rights are needed, and nothing is added to Matlab or to the system.
- They are **optional**. If you refuse the download, the assistant opens in a terminal window of your system instead.
- They could be distributed with Brainstorm, except one library (**pty4j**), which has a **license problem** to solve first.

## What you need

| | Installed by | Required for |
|---|---|---|
| Claude Code or Codex | You | Using the assistant at all |
| 10 Java libraries (list below) | Brainstorm, after you accept | The **Terminal** view inside the Brainstorm window |
| Java 8 | Already included in Matlab (tested: R2024a, R2024b) | The **Chat** and **Terminal** views inside the Brainstorm window |

The libraries are only for the display. They are not related to the connection options of the button "Connect to Brainstorm" (see `assistant_help.txt`).

## Why these libraries are needed

Claude Code and Codex are programs for a terminal: they draw menus, colors and boxes, and react to each key. They refuse to start if they are not connected to a real terminal. Two functions are missing in Matlab and in Java:

1. **Creating a terminal that a program accepts** (a "pseudo-terminal"). Each operating system has its own way to do this, and Java has no function for it. This is the role of **pty4j**.
2. **Drawing this terminal in a window**: interpreting the codes for colors, cursor and menus, and sending the keys. This is the role of **JediTerm**, the terminal used in the JetBrains editors (IntelliJ, PyCharm).

The text boxes of Matlab and Java cannot replace them: they only display plain text. The 8 other libraries are used by these two.

## List of the libraries

| Library | Version | Size | Role | License |
|---|---|---|---|---|
| JediTerm (`jediterm-pty`) | 2.45 | 305 KB | Draws the terminal | LGPL 3 or Apache 2.0 |
| **pty4j** | 0.12.10-jdk8 | 1.6 MB | Creates the pseudo-terminal (Windows, macOS, Linux) | **EPL 1.0** |
| JNA (`jna`) | 5.12.1 | 1.9 MB | Calls the functions of the operating system; used by pty4j | LGPL 2.1 or Apache 2.0 |
| JNA Platform (`jna-platform`) | 5.12.1 | 1.4 MB | Same, definitions for each system | LGPL 2.1 or Apache 2.0 |
| PureJavaComm | 0.0.11.1 | 141 KB | Low-level terminal functions; used by pty4j | BSD |
| Guava | 25.1-jre | 2.7 MB | General functions; used by JediTerm | Apache 2.0 |
| reload4j | 1.2.25 | 333 KB | Log messages of JediTerm (maintained replacement of log4j 1.x) | Apache 2.0 |
| SLF4J (`slf4j-api`) | 1.7.36 | 41 KB | Log messages of pty4j | MIT |
| SLF4J NOP (`slf4j-nop`) | 1.7.36 | 4 KB | Disables these messages | MIT |
| JetBrains annotations | 20.1.0 | 26 KB | Code annotations; used by JediTerm and pty4j | Apache 2.0 |

These versions were selected because they work with Java 8. Recent versions of JediTerm and pty4j may require a newer Java: do not update them without testing.

## Where they are installed

| System | Folder |
|---|---|
| Windows | `C:\Users\<name>\.brainstorm\assistant_terminal\` |
| macOS | `/Users/<name>/.brainstorm/assistant_terminal/` |
| Linux | `/home/<name>/.brainstorm/assistant_terminal/` |

- **Source:** the official repositories `packages.jetbrains.team` and `repo1.maven.org`.
- **Verification:** the SHA-256 fingerprint of each file is written in the code of Brainstorm (`bst_assistant.m`). A file that is different is deleted and never used.
- **Once per user:** the files are used again by all the versions of Matlab, and kept when Brainstorm is updated.
- **Separated from Matlab:** Matlab includes an old version of JNA (4.1) that does not work with pty4j. The libraries are loaded separately, so they do not replace or modify the ones of Matlab.
- **Temporary files:** while running, the libraries may copy small system files to the temporary folder of the computer (for example `jna*.dll`).

**To uninstall:** close Matlab, then delete the folder `assistant_terminal`. Brainstorm will ask again the next time you open the Terminal view.

**Computer without internet:** copy the folder `assistant_terminal` from another computer.

## Without these libraries

The assistant opens in a terminal window of the system, with the same functions and the same connection options. The only differences: it is not docked in the Brainstorm tabs, and you have to close it yourself. This is also what happens if the version of Java does not support the embedded terminal (Java 15 or newer).

## Can they be distributed with Brainstorm?

**Technically: yes.** 8.4 MB is small, and one set of files covers Windows, macOS and Linux.

**Legally: yes for 9 of the 10 libraries. pty4j needs a decision.** Brainstorm is distributed under the GPL 3:

- LGPL, Apache 2.0, BSD and MIT licenses can be combined with the GPL 3, if their license texts are included.
- pty4j uses the **Eclipse Public License 1.0**, which the Free Software Foundation lists as [incompatible with the GPL](https://www.gnu.org/licenses/license-list.en.html#EPL).

The options, for the maintainers of Brainstorm:

| Option | Advantages | Disadvantages |
|---|---|---|
| **A. Download on demand** (current) | Nothing to distribute, the user decides, smaller package | Internet needed the first time |
| **B. Brainstorm plugin** | Same as A, and visible in the Plugins menu (install, update, uninstall) | Some development: the plugin system is designed for Matlab code, not for Java libraries |
| **C. Include everything, with a GPL exception** | Nothing to download | The copyright holders of Brainstorm have to add a [permission for pty4j](https://www.gnu.org/licenses/gpl-faq.en.html#GPLIncompatibleLibs) to the license |
| **D. Include 9 libraries, download only pty4j** | Compatible licenses only | A download is still needed: little benefit compared to A |

**Recommendation:** keep A for now, and consider C if users really need an installation without internet. Downloading the library separately avoids distributing it, but it does not necessarily settle the license question: ask the technology transfer office of the university before the official release. This page is not legal advice.

**Compiled version:** the same download should work, since the files are saved in the user folder. This was not tested yet. With option C, the files should stay out of the Java class path of the application, otherwise they could conflict with the libraries of Matlab: to be tested as well.

## For developers

General documentation: [developer_guide.md](developer_guide.md)

| File | Content |
|---|---|
| `toolbox/core/bst_assistant.m` | `GetTerminalLibs`: list of the libraries (addresses, SHA-256). `InstallTerminal`: download. `CreateEngine`: loading |
| `java/bst_terminal.js` | Code that controls the terminal |
| `toolbox/gui/panel_assistant.m` | Assistant tab |

To install the libraries without the confirmation window: `bst_assistant('InstallTerminal', 0)`

Tested on Windows 11 with Matlab R2024a and R2024b. Not tested yet: macOS, Linux, other versions of Matlab, compiled version of Brainstorm.
