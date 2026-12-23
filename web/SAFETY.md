# Safety of the Brainstorm web interface

For users and developers without knowledge of computer safety. State: 2026-12-23.

## In short
- Brainstorm runs on **your computer**. The web browser is only its window. Your data are not sent to a web site by this interface.
- Each start creates a new secret key. **A person who has the full address of the page can use your Brainstorm, and can run MATLAB code as you.** Treat this address like a password.
- We tested 22 attacks on 2026-12-23. All of them are stopped.
- This was checked by us and by AI reviewers, not by a safety company. Do not use it as a public web site or for many users.

## Five rules for the users
1. Do not share the address of the page, also not in a screenshot, an e-mail or a bug report (the part after `#`).
2. Quit with the red button of Brainstorm, not only by closing the tab. Save your changes before.
3. Do not work on the same protocol with the desktop and the web version at the same time. The web version asks before it replaces the work of the other one. The desktop version does not ask.
4. Open only files, scripts and plugins from people that you trust. As in the desktop version, they can run code.
5. From another computer, use only an SSH tunnel (see README). Never open the port of Brainstorm in the firewall.

## What can happen, and what protects you
| Danger, in simple words | Protection | Checked how |
|---|---|---|
| A person on the internet or on the network connects to Brainstorm | It listens only inside your computer (address 127.0.0.1) | Attack test |
| A web site that you visit sends commands to Brainstorm in secret | Requests from other sites and with a false address are refused | Attack test |
| Someone without the key sends a command, reads a folder or the events | Refused | Attack test |
| Another user of the same server connects | Linux: only programs of the same user are accepted. Windows and macOS: only the key protects | Attack test, IPv4 and IPv6 |
| Another user sees the start link in the list of programs | The link works once, for 2 minutes. On Linux the user check refuses the others | Attack test |
| The page asks for a file that is not part of the page | Refused | Attack test, 5 forms |
| A very large message fills the memory before the login | Limit of 4 KB before the login | Attack test |
| A wrong program pretends to be MATLAB | A second secret between MATLAB and the gateway | Automatic test |
| A name or a report contains harmful web code | Names are shown as text. Reports are shown in a closed frame that cannot run code | Read in the code |
| A harmful link in a file | Only http and https links open, in a separate tab | Read in the code |
| Known problems in the packages of the page | `npm audit`: 0 known problems on 2026-12-23 | Tool |
| Other users read the diagnostic file (`--log`) | Readable only by you | Attack test, also for a file that existed before |

## Safety of your data
| Danger | Protection | State |
|---|---|---|
| Quit with unsaved events or channels | Brainstorm asks: save, do not save, or cancel. If no page is open, it **saves** the changes | Automatic test with the real MATLAB: cancel, then save |
| MATLAB stops suddenly | The database is saved after 30 seconds without work | Automatic test. Changes that you did not save in a figure can be lost |
| You close the tab | Brainstorm continues for some minutes, then saves and stops. You can open the page again | Automatic test |
| Two tabs open | Both show the same session, the changes appear in both | Text fields corrected, to test |
| The same database is open in two windows (desktop and web, or web and web) | The web version asks before the start. Before it saves, it compares the date of the file. If another window saved the protocol, it asks: reload (keeps the work of both), replace, or later. Preferences and new protocols of both windows are kept | Automatic test with two web sessions. The desktop version still replaces the file without a question |

## What is not protected
- A program that already runs under your own account. It can read your files without Brainstorm.
- The administrator of the computer.
- On Windows and macOS, another user of the same computer who gets the key.
- A mistake in a script or plugin that you start yourself.
- Brainstorm itself can contact its web site as before (updates, plugins). The first build of the page downloads packages from npm.

## Decision still open
Desktop and web on the same database: the web version is protected, the desktop version is not. If the desktop version saves last, its list of files replaces the list of the web version. The recordings and results stay on the disk: right-click on the protocol > Reload finds them again. A complete protection needs the same test in the desktop version (`db_save.m`), or a lock of the database.

## If you think that somebody used your session
1. Quit Brainstorm, or stop its Node.js and MATLAB programs. The old key stops working at once.
2. Start again: there is a new key.
3. Look at the modification dates in your database, and restore your backup if necessary.
4. Tell the developers what happened, without the address of the page.

## For the developers
- Do not change without a new review: `web/gateway/src/server.js` (key, address, limits), `peer.js` (user), `matlab.js` (secret, closing), `web/contract/commands.json` (allowed commands), `ComponentView.tsx` (`sandbox` of the reports: never add `allow-scripts`).
- Never put the key in a command line, a log, a commit or an address before the `#`.
- Never listen on 0.0.0.0. Use of Brainstorm by several people through a server needs a new design: login, HTTPS, one process per user.
- Before each release: gateway tests, attack test, `npm audit`, review by a second person.
- Numeric fields use `str2num` of MATLAB, as on the desktop: they can run code. This is why the key is so important.

## Words
- **Gateway**: small program between the page and MATLAB. It refuses what is not allowed.
- **Key**: long random secret, new at each start.
- **127.0.0.1**: address that exists only inside your computer.
- **SSH tunnel**: closed and encrypted path between two computers.
