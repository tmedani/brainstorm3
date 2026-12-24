// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { call, listen, quit, readKey, restart, sendAnswer, setContext } from '../api/connection';
import { getActionTime, PAGE } from '../api/page_time';
import { toList } from '../api/decode';
import type {
  ExplorerMode, MenuItem, ServerEvent, SessionInfo, TreeAnswer,
} from '../api/types';
import { takePicture } from '../graphics/picture';
import { buildTree, EMPTY_TREE, getAncestors } from '../tree/model';
import { applyLayout, refreshWeights } from './desk';
import { forgetDrawings, graphics, openPopup, readDrawings, receiveDrawing } from './drawing';
import { notify, run, showToast } from './messages';
import { getState, NO_FIGURES, setState } from './store';
import { addOutput } from '../text/terminal';

// ===== SESSION =====
export async function start(): Promise<void> {
  const hasKey = await readKey().catch(() => false);
  if (!hasKey) {
    setState({ session: 'refused' });
    return;
  }
  void listen(receive, (session) => setState({ session, progress: null, question: null }));
}

let slowTimer = 0;

function receive(event: ServerEvent): void {
  switch (event.event) {
    case 'state': {
      const wasOpen = getState().info !== null && !['lost', 'full', 'stopped', 'failed', 'starting'].includes(getState().session);
      // The connection was lost: the older answers may not contain the last changes
      if (getState().session === 'lost') generation++;
      setState({ session: event.state, reason: event.reason, log: event.log });
      clearTimeout(slowTimer);
      if (event.state === 'busy') slowTimer = window.setTimeout(() => setState({ isSlow: true }), 400);
      else setState({ isSlow: false });
      // End of the long command: the folders that are not read yet can be read now
      if (event.state === 'ready' && isSnapshot) void refreshTree();
      if (event.state === 'starting') closeSession();
      if ((event.state === 'ready' || event.state === 'busy') && !wasOpen) void openSession();
      break;
    }
    case 'log':
      setState((s) => ({ output: addOutput(event.isAll ? '' : s.output, event.text) }));
      break;
    case 'progress':
      setState({ progress: event.isVisible ? event : null });
      break;
    case 'question':
      // MATLAB needs a picture of a figure: nothing to ask to the user
      if (event.type === 'picture') void takePicture(graphics, event.figure ?? 0, event.ratio ?? devicePixelRatio).catch((err: Error) => ({ error: err.message })).then((picture) => sendAnswer(event.id, picture)).catch(() => {});
      else setState({ question: event });
      break;
    case 'question.closed':
      setState((s) => (s.question?.id === event.id ? { question: null } : {}));
      break;
    case 'message':
      notify(event.level, event.title, event.message);
      break;
    case 'error':
      notify('error', event.title, event.message, event.details);
      break;
    case 'text':
      setState({ text: { title: event.title, text: event.text } });
      break;
    case 'link':
      openLink(event.url);
      break;
    case 'clipboard':
      void copyText(event.text);
      break;
    case 'tree':
      if (event.reveal) [revealId, revealTime] = [event.reveal, getActionTime(event.clickTime ?? 0)];
      if (event.tree) {
        // Before the first reading, openSession() reads everything
        if (getState().info === null) break;
        applyTree(event.tree);
        isSnapshot = true;
      } else void refreshTree();
      break;
    case 'tree.marked': {
      const marked = new Set(toList(event.ids));
      const bad = new Set(toList(event.bad));
      setState((s) => {
        const nodes = s.tree.nodes;
        for (const node of nodes.values()) {
          node.isMarked = marked.has(node.id);
          node.isBad = bad.has(node.id);
        }
        return { tree: { ...s.tree } };
      });
      break;
    }
    case 'tree.edit':
      setState({ editing: event.id });
      break;
    case 'draw':
      receiveDrawing(event);
      break;
    case 'layout':
      applyLayout(event);
      void refreshWeights();
      break;
    case 'popup':
      openPopup(toList(event.items), event.component);
      break;
    default:
      break;
  }
}

/** The browser can refuse to write in the clipboard: then, show the text. Only the page in front can do it. */
export async function copyText(text: string): Promise<void> {
  if (!document.hasFocus()) return;
  try {
    await navigator.clipboard.writeText(text);
    showToast('Copied to the clipboard');
  } catch {
    setState({ text: { title: 'Copy this text', text } });
  }
}

/** The browser can refuse to open a page: then, show the link. */
function openLink(url: string): void {
  if (!/^https?:\/\//i.test(url)) return;
  const page = window.open('about:blank', '_blank');
  if (page) {
    page.opener = null;
    page.location.href = url;
  } else {
    notify('info', 'Open a web page', '', '', url);
  }
}

/** Changes when MATLAB starts again, or when the connection comes back: the answers to the older requests are ignored */
let generation = 0;

function closeSession(): void {
  generation++;
  lastClick = 0;
  forgetDrawings();
  setState({
    ...NO_FIGURES, info: null, tree: EMPTY_TREE, selection: [], progress: null, question: null, searches: [], iSearch: 0,
  });
}

/** Generation that is being read */
let opening = -1;

/** Reads everything: also after a reload of the page, the figures are still open in MATLAB. */
async function openSession(): Promise<void> {
  if (opening === generation) return;
  const mine = generation;
  opening = mine;
  try {
    const info = await call<SessionInfo>('session.info');
    // MATLAB started again during this time: another reading is in progress
    if (mine !== generation) return;
    const isRead = await refreshTree();
    if (mine !== generation) return;
    if (!isRead) throw new Error('The database explorer was not read.');
    await readDrawings();
    if (mine !== generation) return;
    // The page is displayed only when it is complete
    setState({ info });
  } catch (err) {
    console.error(err);
    // MATLAB waits for an answer, or it is busy: the question is displayed, then try again
    setTimeout(() => ['ready', 'busy'].includes(getState().session) && mine === generation && void openSession(), 1000);
  } finally {
    if (opening === mine) opening = -1;
  }
}

/** MATLAB may be writing a file: never stopped during a command without a confirmation. */
export async function stopMatlab(isRestart: boolean): Promise<void> {
  const title = isRestart ? 'Restart MATLAB' : 'Quit';
  const send = (isForced: boolean) => void run(isRestart ? restart(isForced) : quit(isForced), title);
  const isWorking = () => getState().session === 'busy' && !getState().question;
  // Most of the commands are short
  if (isWorking()) await new Promise((resolve) => setTimeout(resolve, 600));
  if (!isWorking()) {
    send(false);
    return;
  }
  notify('warning', title, 'Brainstorm is still working. If you stop it now, the results are lost and the file that is being written can be damaged.', '', undefined, [
    { text: 'Cancel', run: () => {} },
    { text: 'Stop now', run: () => send(true) },
    { text: 'Stop when it is finished', run: () => {
      showToast('Brainstorm stops at the end of the computation.');
      send(false);
    } },
  ]);
}

// ===== DATABASE EXPLORER =====
let treeRequest: Promise<boolean> | null = null;
let isTreeOld = false;
/** The last tree was received during a command */
let isSnapshot = false;
/** Node to show after the next update of the tree, and the last click that MATLAB received before */
let revealId = '';
let revealTime = 0;
/** Last selection of the user, in milliseconds: MATLAB cannot replace it with an older one. The key Delete would delete another file. */
let lastClick = 0;

/**
 * Several changes at the same time: the tree is read only once.
 * @returns False if the tree could not be read
 */
export function refreshTree(): Promise<boolean> {
  isTreeOld = true;
  treeRequest ??= (async () => {
    const mine = generation;
    while (isTreeOld) {
      isTreeOld = false;
      isSnapshot = false;
      const answer = await call<TreeAnswer>('tree.get');
      if (mine !== generation) return false;
      applyTree(answer);
      // The folders that were open and that must be read again
      const { tree, opened } = getState();
      for (const id of opened) if (tree.nodes.get(id)?.isLazy) void call('tree.expand', { id }).catch(() => {});
    }
    return true;
  })().catch((err) => {
    console.error(err);
    return false;
  }).finally(() => {
    treeRequest = null;
  });
  return treeRequest;
}

function applyTree(answer: TreeAnswer): void {
  const tree = buildTree(answer);
  const names = toList(answer.protocols);
  const { opened, selection, mode, context } = getState();
  const isOtherProtocol = context !== answer.context;
  setContext(answer.context);
  // The same names of files can exist in the two protocols: nothing stays selected, the key Delete would delete a file of the other one
  if (isOtherProtocol && context !== 0) revealId = '';
  const isOther = isOtherProtocol || mode !== answer.mode;
  const next = new Set(isOther ? [] : [...opened].filter((id) => tree.nodes.has(id)));
  // Result of a search
  if (answer.expand === 'all') tree.nodes.forEach((n) => n.children.length > 0 && next.add(n.id));
  if (answer.expand === 'none') next.clear();
  for (const root of tree.roots) next.add(root.id);
  const isAnswer = tree.nodes.has(answer.reveal);
  const reveal = tree.nodes.get(isAnswer ? answer.reveal : revealId);
  const isNewer = (isAnswer ? getActionTime(answer.clickTime ?? 0) : revealTime) >= lastClick;
  // Not in this tree: maybe in the next one
  if (reveal || !isTreeOld) revealId = '';
  if (reveal) [...getAncestors(reveal), reveal.id].forEach((id) => next.add(id));
  // Only one subject: show its content
  if (isOther && tree.roots[0]?.children.filter((n) => n.type === 'studysubject' || n.type === 'subject').length === 1) {
    tree.roots[0].children.forEach((n) => next.add(n.id));
  }
  const kept = isOtherProtocol ? [] : selection.filter((id) => tree.nodes.has(id));
  setState({
    tree,
    opened: next,
    selection: reveal && isNewer ? [reveal.id] : kept,
    mode: answer.mode,
    iProtocol: answer.iProtocol,
    context: answer.context,
    isReadOnly: answer.isReadOnly,
    searches: toList(answer.searches),
    iSearch: answer.iSearch,
    protocols: toList(answer.iProtocols).map((index, i) => ({ index, name: names[i]! })),
    ...(isOtherProtocol ? { editing: null } : {}),
  });
}

export function setNodeOpen(id: string, isOpen: boolean): void {
  setState((s) => {
    const opened = new Set(s.opened);
    if (isOpen) opened.add(id);
    else opened.delete(id);
    return { opened };
  });
  if (isOpen && getState().tree.nodes.get(id)?.isLazy) void run(call('tree.expand', { id }), 'Database explorer');
}

const FOLDERS = new Set([
  'folder', 'subjectdb', 'studydbsubj', 'studydbcond', 'subject', 'studysubject', 'condition', 'rawcondition', 'study', 'defaultstudy',
  'datalist', 'matrixlist', 'loading',
]);

/** Double-click: opens the file, or the folder. */
export function openNode(id: string): void {
  const { tree, opened } = getState();
  const node = tree.nodes.get(id);
  if (!node) return;
  if (FOLDERS.has(node.type)) setNodeOpen(id, !opened.has(id));
  else void run(call('tree.open', { id }), 'Open file');
}

/** The user selects files. isClick: the study of this node becomes the current one */
export function selectNodes(ids: string[], isClick = ids.length === 1): void {
  const time = Math.max(Date.now(), lastClick + 1);
  lastClick = time;
  setState({ selection: ids });
  void call('tree.click', { id: isClick ? ids[0] : '', time, page: PAGE }).catch(() => {
    // MATLAB does not know this click
    if (lastClick === time) lastClick = 0;
  });
}

export async function renameNode(id: string, name: string): Promise<void> {
  setState({ editing: null });
  const node = getState().tree.nodes.get(id);
  if (!node || name.trim() === '' || name === node.name) return;
  await run(call('tree.rename', { id, name: name.trim() }), 'Rename');
}

/** Menu of the searches, or click on the tab of a search. */
export const search = (action: 'menu' | 'select' | 'close' | 'tabmenu', index = -1) => run(call('tree.search', { action, index }), 'Search');

export const setMode = (mode: ExplorerMode) => run(call('tree.mode', { mode }), 'Database explorer');
export const setProtocol = (iProtocol: number) => run(call('protocol.select', { iProtocol }), 'Change protocol');

/** Click on an item of a menu. */
export async function runMenu(id: number, value?: number): Promise<void> {
  await run(call('menu.run', { id, value }));
}

/** Same as the item of the menu File */
export async function editPreferences(): Promise<void> {
  const answer = await run(call<{ items: MenuItem[] }>('menu.main', { name: 'File' }), 'Edit preferences');
  const item = answer && toList(answer.items).find((i) => i.kind === 'item' && i.text === 'Edit preferences');
  if (item && 'id' in item && typeof item.id === 'number') await runMenu(item.id);
}
