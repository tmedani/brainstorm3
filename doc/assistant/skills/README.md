# Skills of the Brainstorm assistant

Each folder is a **skill**: a guide that the assistant opens only when the question needs it. They are copied to the workspace of the assistant every time it starts (`bst_skills.m`).

| Skill | Content | Reviewed by an expert |
|---|---|---|
| `brainstorm-scripting` | Find the functions, structure of a script, check the results | Not yet |
| `brainstorm-data-safety` | Calls that delete or replace data, calls that open a dialog window | Not yet |
| `brainstorm-preprocessing` | Filters, artifacts, epochs, averages | Not yet |
| `brainstorm-sources` | Head models, noise covariance, sources | Not yet |
| `brainstorm-seeg` | MRI, CT, implantation, contacts | Not yet |

## Add or modify a skill
1. Create the folder `brainstorm-<topic>/` with a file `SKILL.md`. The header contains the `name` (same as the folder: lowercase letters, numbers and dashes) and the `description`. The assistant always sees the description, and uses it to decide when to open the skill: write what the skill contains **and when to use it**.
2. Keep `SKILL.md` short (less than 200 lines). Put the details in `references/`, and say when to read them.
3. Write what the assistant cannot find easily by itself: choices, order of the steps, traps, how to check the result. The code is already available to the assistant: do not copy the documentation of the functions.
4. Run in Matlab, with Brainstorm started: `bst_skills('Check')`. It returns the functions, the processes and the options that do not exist in the code.
5. Ask an expert of the topic to review it, and update the table above.

## Rules
- No personal information: no name, path, project, or data from a real subject.
- No computation time or number measured on one computer or one dataset, unless it is presented as an example.
- When there is no consensus, give the options and the tutorial page, not a personal preference.
- Never tell the assistant to start another Matlab or Brainstorm: this can corrupt the database of the user.
