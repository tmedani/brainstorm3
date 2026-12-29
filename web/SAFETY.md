# Safety of the Brainstorm web interface

For users and developers without knowledge of computer safety. State: 2026-12-24.

## In short
- Brainstorm runs on **your computer**. The web browser is only its window. Your data are not sent to a web site by this interface.
- Each start creates a new secret key. **A person who has the full address of the page can use your Brainstorm, and can run MATLAB code as you.** Treat this address like a password.
- We tested 22 attacks on 2026-12-23, on one Linux computer, with the small program between the page and MATLAB. These 22 attacks were stopped. Other attacks were not tested, and no attack was tested on Windows or macOS.
- **Your data can be lost, as with every program. Keep a copy of your database on another disk.** Try this version first with a copy of your data.
- This was checked by us and by AI reviewers, not by a safety company. Do not use it as a public web site or for many users.

## Six rules for the users
1. Do not share the address of the page, also not in a screenshot, an e-mail or a bug report (the part after `#`).
2. Save your changes, then select File > Quit. Do not only close the tab. (The red cross only closes the figures.)
3. Use only one Brainstorm at a time for one database: desktop or web, not both. The web version shows a warning, but it cannot prevent every loss.
4. Open only files, scripts and plugins from people that you trust. As in the desktop version, they can run code.
5. From another computer, use only an SSH tunnel (see README). Never open the port of Brainstorm in the firewall.
6. Make a copy of your database regularly, and before each update. Check from time to time that the disk is not full.

## What can happen, and what protects you
| Danger, in simple words | Protection | Checked how |
|---|---|---|
| A person on the internet or on the network connects to Brainstorm | It listens only inside your computer (address 127.0.0.1) | Attack test |
| A web site that you visit sends commands to Brainstorm in secret | Requests from other sites and with a false address are refused | Attack test |
| Two users of the same installation start it for the first time at the same moment | Only one of them builds the page, the other one waits. Two computers with the same shared folder: the second one waits only 20 minutes, so wait until the first one has finished before you start on the other one | Automatic test on one computer |
| Someone without the key sends a command, reads a folder or the events | Refused | Attack test |
| Another user of the same server connects | Linux: only the programs of the same user and of the administrator are accepted. This check does not work if the system hides its list of connections (`/proc`), and it is weaker in Linux inside Windows (WSL). In these cases, and on Windows and macOS, only the key protects | Attack test on Linux, IPv4 and IPv6 |
| Another user sees the start link in the list of programs | The link works once, for 2 minutes. On Linux the user check refuses the others. **On Windows and macOS, another user who is faster than your browser could use it** (the page then says that the link was already used: quit and start again) | Attack test on Linux. Not tested on Windows and macOS |
| The page asks for a file that is not part of the page | Refused, also for a link in the folder of the page that points to another place. Not protected: a program of your own account that replaces a file at the same moment | Attack test, 5 forms; automatic test for the links |
| Another user reads the key in a file. While the page is open, two files of the folder `.brainstorm` contain it: `web_is_open.json` (used by the desktop version to open the page) and `web_messages.log` (messages, when you start with `brainstorm web`) | Linux and macOS: both files are created readable only by you. Windows: the rules of your user folder apply, and `web_messages.log` is not created. The key does not work anymore when Brainstorm is closed. Do not send these files in a bug report. The key is never sent to the program that answers on the port: both must show that they know it | Automatic test on Linux. Not tested on Windows and macOS |
| The port is the same at each start (`web_port.json`): another program can use it before Brainstorm | Brainstorm then takes another port. The port is not a secret: only the key protects, and it is new at each start | Automatic test |
| A very large message fills the memory before the login | Limit of 4 KB before the login | Attack test |
| A wrong program pretends to be MATLAB | A second secret between MATLAB and the gateway | Automatic test |
| A name or a report contains harmful web code | Names are shown as text. Reports are shown in a closed frame that cannot run code | Read in the code |
| A harmful link in a file | Only http and https links open, in a separate tab | Read in the code |
| Known problems in the packages of the page | `npm audit`: 0 known problems on 2026-12-23 | Tool |
| Other users read the diagnostic file (`--log`) | Linux and macOS: the file is made readable only by you, if the folder and the file are yours. If this is not possible, a warning is displayed and the messages are still written: use another file. Windows: the rules of the folder apply | Attack test on Linux, also for a file that existed before |

## Safety of your data
| Danger | Protection | State |
|---|---|---|
| Quit with unsaved events or channels | Brainstorm asks: save, do not save, or cancel. If no page is open, it saves the changes without a question. If the disk cannot be written, they can be lost | Automatic test with the real MATLAB: cancel, then save |
| The program between the page and MATLAB stops | MATLAB tries to save the events, the channels and the list of files, then it stops. If the disk cannot be written, they can be lost | Automatic test with the real MATLAB |
| MATLAB stops suddenly | Brainstorm tries to save the list of files, the preferences and the pipelines after 30 seconds without work. **The changes in a figure that you did not save (events, bad channels) are lost** | Automatic test |
| The disk is full, or the file cannot be written | When the problem is detected, a message is displayed and Brainstorm tries again after some minutes. When you quit, it checks the files and asks before it closes without saving. Some problems can still happen without a message | Automatic test with a file that cannot be written. **Not protected:** Brainstorm writes over the old file (as the desktop version). If the disk becomes full or the computer stops at this moment, this file can be damaged: use your copy |
| You close the tab | Normally, Brainstorm stops about 10 minutes later: it finishes its computation, saves, and stops, if the disk can be written. You can open the page again before this moment. After it, start Brainstorm again. With the option `--keep`, it does not stop | Automatic test |
| The computer sleeps (laptop closed) for more than one minute | Before 2026-12-29, MATLAB stopped after the sleep: it saved, but the figures and the work in progress were closed. Now MATLAB sees that it was asleep and waits for the page again | Tested on Linux with a script (not in the automatic tests): the page server and MATLAB stopped 70 seconds (`kill -STOP`), as during a sleep. Not tested with a real sleep of Windows or macOS |
| You force MATLAB to stop (Restart, or Ctrl+C two times), on Windows | `matlab.exe` only starts the real MATLAB. Before 2026-12-29, only `matlab.exe` was stopped, and the real MATLAB could continue (computation, licence, files saved later). Now the whole group of programs is stopped (`taskkill /T`) | Read. Windows test pending |
| Two tabs open | Both show the same session. The changes normally appear in both when the command is finished. If both write in the same field, the last one that validates it wins | Automatic test |
| The same database is open in two windows (desktop and web, or web and web) | Each version displays a warning at its start if the other one is open: the web version reads the marker file `is_started.txt` (each version removes only its own line when it closes), the desktop version finds the open page and gives a button to go to it. Before it saves, it compares the date of the file. If another window saved the protocol, it asks: reload, replace, or later. "Reload" reads the files on the disk again: the files of both windows are there, but changes of names or of other information in the list can be lost. In the preferences, new protocols, montages, pipelines and searches of both windows are kept; if both changed the same one, only the version of the window that saves last stays | Automatic test with two web sessions. **Not protected:** two windows that save at the same moment, and the desktop version, which replaces the file without a question |

## What is not protected
- A program that already runs under your own account. It can read your files without Brainstorm.
- The administrator of the computer.
- On Windows and macOS, another user of the same computer who gets the key or the start link.
- The disk: Brainstorm makes no copy of your database.
- Plugins: an update of a plugin while another Brainstorm uses it.
- A mistake in a script or plugin that you start yourself.
- Brainstorm itself can contact its web site as before (updates, plugins). The first build of the page downloads packages from npm.

## Decision still open
Two windows on the same database: the web version reduces the danger, it does not remove it. If the desktop version saves last, its list of files replaces the list of the web version. The recordings and results stay on the disk: right-click on the protocol > Reload finds them again, if these files are not damaged. A complete protection needs a lock of the database that the desktop version respects too. This changes the desktop version: the Brainstorm team must decide.

## If you think that somebody used your session
1. Quit Brainstorm. If it asks a question or waits for a computation, the key still works until the end: to be faster, stop the program `node` of Brainstorm with the task manager of your computer (or press Ctrl+C two times in the window where it was started). The old key does not work anymore when this program is stopped.
2. Start again: there is a new key.
3. Look at the modification dates in your database, and restore your backup if necessary.
4. Tell the developers what happened, without the address of the page.

## For the developers
- Do not change without a new review: `web/gateway/src/server.js` (key, address, limits), `peer.js` (user), `matlab.js` (secret, closing), `web/contract/commands.json` (allowed commands), `ComponentView.tsx` (`sandbox` of the reports: never add `allow-scripts`).
- Never put the key in a command line, a commit or an address before the `#`. Two files contain it, see the table: they must stay readable only by the user.
- Never listen on 0.0.0.0. Use of Brainstorm by several people through a server needs a new design: login, HTTPS, one process per user.
- Before each release: gateway tests, attack test, `npm audit`, review by a second person.
- Numeric fields use `str2num` of MATLAB, as on the desktop: they can run code. This is why the key is so important.

## Words
- **Gateway**: small program between the page and MATLAB. It refuses what is not allowed.
- **Key**: long random secret, new at each start.
- **127.0.0.1**: address that exists only inside your computer.
- **SSH tunnel**: closed and encrypted path between two computers.
