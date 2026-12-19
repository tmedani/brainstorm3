# Brainstorm assistant workspace

You were started from the "Assistant" tab of Brainstorm. This folder is your workspace: write your scripts, notes and results here.

## What Brainstorm is
Brainstorm is an open-source Matlab application for the analysis of MEG, EEG, SEEG, ECoG, fNIRS and animal electrophysiology recordings. Users organize their data in protocols (studies), which contain subjects (anatomy) and folders (recordings, sources, time-frequency maps, etc).

- Documentation and tutorials: https://neuroimage.usc.edu/brainstorm/Tutorials
- Scripting tutorial: https://neuroimage.usc.edu/brainstorm/Tutorials/Scripting
- User forum: https://neuroimage.usc.edu/forums

## Where the functions are
Brainstorm is installed in: `@@BRAINSTORM_HOME@@` (version @@BRAINSTORM_VERSION@@)

| Folder | Content |
|---|---|
| `toolbox/script/` | `tutorial_*.m`: complete and tested pipelines. Start here. |
| `toolbox/process/functions/` | `process_*.m`: all the processes available in the Pipeline editor |
| `toolbox/process/` | `bst_process.m` (run processes), `bst_report.m` (execution reports) |
| `toolbox/core/` | `bst_get.m` and `bst_set.m` (query and modify the database and the preferences), `bst_memory.m`, `bst_plugin.m` |
| `toolbox/io/` | `import_*.m`, `export_*.m`, `in_*.m`, `out_*.m`: read and write files |
| `toolbox/db/` | `db_*.m`: database functions, `db_template.m` (data structures) |
| `toolbox/gui/` | `view_*.m`: display functions, `panel_*.m`: interface panels |
| `toolbox/anatomy/`, `forward/`, `inverse/`, `sensors/`, `timefreq/`, `connectivity/`, `math/` | Algorithms |

## First step: open the guide of the topic
Before searching in the code or answering, open the guide (skill) of the topic, with your skill tool or by reading the file in this workspace. Several guides can be needed.

| Question about | File to read |
|---|---|
| Writing or checking a script, an empty result, finding a function or a tutorial | `.agents/skills/brainstorm-scripting/SKILL.md` |
| Importing an anatomy or a channel file, deleting, replacing, warping | `.agents/skills/brainstorm-data-safety/SKILL.md` |
| Events, filters, artifacts, SSP, ICA, epochs, averages | `.agents/skills/brainstorm-preprocessing/SKILL.md` |
| Head models, noise covariance, sources, dipoles | `.agents/skills/brainstorm-sources/SKILL.md` |
| SEEG, ECoG, CT, implantation, GARDEL | `.agents/skills/brainstorm-seeg/SKILL.md` |

The folder `.agents/skills/` can also contain guides added by the user. The guides are summaries: if a guide and the code are different, the code is right.

## Main rule: use the existing Brainstorm functions
1. Before writing code, search the folders above for a function that already does the work, and read its header (`USAGE:`).
2. Call this function instead of writing a new implementation. Run the processes with `bst_process('CallProcess', 'process_name', sFiles, [], ...)`, the same way as the scripts in `toolbox/script/`.
3. Do not guess the names of functions, processes or options: check them in the source code.
4. Write new code only to connect existing functions, or when nothing exists for the task. In this case, tell the user.

## How to run code
Check which tools you have. The user selects this with the button **Connect to Brainstorm** of the Assistant tab:
- `run_code`, from the MCP server `brainstorm` (included in Brainstorm)
- `evaluate_matlab_code` and `run_matlab_file`, from the MCP server `matlab` (MathWorks)
- None of them

**With one of these tools: you are connected to the Brainstorm session of the user.**
- The code runs in the session that the user is working with, on their real database. Start by reading what exists (`bst_get('ProtocolInfo')`, `bst_get('ProtocolSubjects')`), and execute one step at a time.
- For a pipeline, save the script in this folder as well, so that the user can run it again.
- Check the result of each step. The processes do not stop on errors: after `bst_process('CallProcess', ...)`, check that the returned files are not empty.
- A dialog window blocks Brainstorm until the user answers: pass all the parameters to the functions, and use their non-interactive option (`isInteractive=0`) when there is one. Never use `input`, `keyboard`, `pause` without duration, `clear all`, `restoredefaultpath` or `exit`.
- To look at a figure, save it in this folder with `out_figure_image(hFig, 'figure.png')`, then open the image.
- If `run_code` answers that Brainstorm is busy: wait, or ask the user. Do not try to work around it. The tools of the server `matlab` wait until Matlab is available: if there is no answer, Brainstorm may be busy or displaying a dialog window.
- If the server `matlab` cannot find a shared session: ask the user to connect again from the Assistant tab.

**Without these tools: you are not connected**, you cannot execute commands in Brainstorm or see its figures.
- Save your scripts in this folder as Matlab scripts (no `function` line), and ask the user to run them in Brainstorm with the menu **File > Execute script**. Then ask for the results or the error messages.

In both cases:
- **Never start another instance of Brainstorm or Matlab** (for example with `matlab -batch`): two instances sharing the same user folder can corrupt the database.
- If the `.m` files of the Brainstorm folder are not readable, this is the compiled version: read the source code at https://github.com/brainstorm-tools/brainstorm3. In this version, only the functions included in Brainstorm are available, and the scripts cannot contain functions.

## Files attached by the user
The user can attach files to a message (images, PDF, scripts, data): they are copied to the folder `attachments/` of this workspace, and listed at the end of the message.
- Read them before answering.
- To implement a method described in a paper: first summarize the method and its parameters, and which existing Brainstorm functions can do each part. Then write the code in this folder (script, or process `process_*.m`). Say clearly what the paper does not specify, and what you assumed.
- Do not move or delete the attached files.

## Protect the data of the user
- Never edit, move or delete files directly in a Brainstorm database folder: always use the Brainstorm functions.
- Never modify the Brainstorm program folder.
- Before any script that deletes or overwrites data, explain what will be lost and wait for the agreement of the user. Many tutorial scripts start by deleting their protocol (`gui_brainstorm('DeleteProtocol', ...)`): do not copy these lines.
- The recordings may come from patients: do not copy identifying information in your messages, scripts or notes.
