// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { call, listen, quit, readKey, restart, setContext } from '../api/connection';
import { toList } from '../api/decode';
import type {
  ExplorerMode, FilesAnswer, FileType, MenuItem, ProcessForm, ProcessInfo, ProcessResult, ServerEvent, SessionInfo, TreeAnswer,
} from '../api/types';
import { buildTree, EMPTY_TREE, getAncestors } from '../tree/model';
import { addFigure, forgetColormaps, forgetFiles, removeFigure } from './figures';
import { applyLink } from './links';
import { notify, run, showToast } from './messages';
import { getState, NO_FIGURES, NO_FILES, setState } from './store';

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
      setState({ session: event.state, reason: event.reason, log: event.log });
      clearTimeout(slowTimer);
      if (event.state === 'busy') slowTimer = window.setTimeout(() => setState({ isSlow: true }), 400);
      else setState({ isSlow: false });
      if (event.state === 'starting') closeSession();
      if ((event.state === 'ready' || event.state === 'busy') && !wasOpen) void openSession();
      break;
    }
    case 'progress':
      setState({ progress: event.isVisible ? event : null });
      break;
    case 'question':
      setState({ question: event });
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
      if (event.reveal) revealId = event.reveal;
      void refreshTree();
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
    case 'process.add':
      void setProcessNodes([...new Set([...getState().processIds, ...toList(event.ids)])]);
      break;
    case 'process.reset':
      void setProcessNodes([]);
      break;
    case 'figure':
      addFigure(event.figure, event.time, event.isFront);
      break;
    case 'figure.closed':
      removeFigure(event.id);
      break;
    case 'figures.closed':
      setState(NO_FIGURES);
      break;
    case 'colormaps':
      forgetColormaps();
      break;
    case 'data':
      setState((s) => ({ dataRevision: s.dataRevision + 1 }));
      break;
    case 'sync':
      applyLink(event);
      break;
    default:
      break;
  }
}

/** The browser can refuse to write in the clipboard: then, show the text. Only the page in front can do it. */
async function copyText(text: string): Promise<void> {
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

function closeSession(): void {
  forgetFiles();
  setState({
    ...NO_FIGURES, info: null, tree: EMPTY_TREE, selection: [], selectedChannels: [], progress: null, question: null,
    processIds: [], processFiles: NO_FILES, processWindow: null,
  });
}

let isOpening = false;

/** Reads everything: also after a reload of the page, the figures are still open in MATLAB. */
async function openSession(): Promise<void> {
  if (isOpening) return;
  isOpening = true;
  try {
    const info = await call<SessionInfo>('session.info');
    setState({ info, figures: [], isUniform: info.isUniform });
    await refreshTree();
    for (const figure of toList(info.figures)) addFigure(figure, info.link.time);
    applyLink(info.link);
  } catch (err) {
    console.error(err);
  } finally {
    isOpening = false;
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
let treeRequest: Promise<void> | null = null;
let isTreeOld = false;
/** Node to show after the next update of the tree */
let revealId = '';

/** Several changes at the same time: the tree is read only once. */
export function refreshTree(): Promise<void> {
  isTreeOld = true;
  treeRequest ??= (async () => {
    while (isTreeOld) {
      isTreeOld = false;
      const answer = await call<TreeAnswer>('tree.get');
      const tree = buildTree(answer);
      const names = toList(answer.protocols);
      const { opened, selection, mode, figures, context, processWindow } = getState();
      const isOtherProtocol = context !== answer.context;
      setContext(answer.context);
      if (isOtherProtocol) forgetFiles();
      if (isOtherProtocol && processWindow) showToast('The protocol was changed: the process window is closed.');
      const isRemoved = figures.length > 0 && [...getState().tree.nodes.values()].some((n) => n.file !== '' && !tree.nodes.has(n.id));
      const isOther = isOtherProtocol || mode !== answer.mode;
      const next = new Set(isOther ? [] : [...opened].filter((id) => tree.nodes.has(id)));
      for (const root of tree.roots) next.add(root.id);
      const reveal = tree.nodes.get(answer.reveal) ?? tree.nodes.get(revealId);
      // Not in this tree: maybe in the next one
      if (reveal || !isTreeOld) revealId = '';
      if (reveal) getAncestors(reveal).forEach((id) => next.add(id));
      // Only one subject: show its content
      if (isOther && tree.roots[0]?.children.filter((n) => n.type === 'studysubject' || n.type === 'subject').length === 1) {
        tree.roots[0].children.forEach((n) => next.add(n.id));
      }
      const kept = selection.filter((id) => tree.nodes.has(id));
      setState({
        tree,
        opened: next,
        selection: reveal ? [reveal.id] : kept,
        mode: answer.mode,
        iProtocol: answer.iProtocol,
        context: answer.context,
        isReadOnly: answer.isReadOnly,
        protocols: toList(answer.iProtocols).map((index, i) => ({ index, name: names[i]! })),
        ...(isOtherProtocol ? { processIds: [], processFiles: NO_FILES, processWindow: null, editing: null } : {}),
        // The files of the figures may have been removed
        ...(isRemoved ? { dataRevision: getState().dataRevision + 1 } : {}),
      });
      // The folders that were open and that must be read again
      for (const id of next) if (tree.nodes.get(id)?.isLazy) void call('tree.expand', { id }).catch(() => {});
    }
  })().catch((err) => console.error(err)).finally(() => {
    treeRequest = null;
  });
  return treeRequest;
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

export function selectNodes(ids: string[]): void {
  setState({ selection: ids });
  // The study of this node becomes the current one
  if (ids.length === 1) void call('tree.click', { id: ids[0] }).catch(() => {});
}

export async function renameNode(id: string, name: string): Promise<void> {
  setState({ editing: null });
  const node = getState().tree.nodes.get(id);
  if (!node || name.trim() === '' || name === node.name) return;
  await run(call('tree.rename', { id, name: name.trim() }), 'Rename');
}

export const setMode = (mode: ExplorerMode) => run(call('tree.mode', { mode }), 'Database explorer');
export const setProtocol = (iProtocol: number) => run(call('protocol.select', { iProtocol }), 'Change protocol');

/** Click on an item of a menu. The menu can change the values of the files: bad channels, for example. */
export async function runMenu(id: number, value?: number): Promise<void> {
  await run(call('menu.run', { id, value }));
  forgetFiles();
  if (getState().figures.length > 0) setState((s) => ({ dataRevision: s.dataRevision + 1 }));
}

/** Same as the item of the menu File */
export async function editPreferences(): Promise<void> {
  const answer = await run(call<{ items: MenuItem[] }>('menu.main', { name: 'File' }), 'Edit preferences');
  const item = answer && toList(answer.items).find((i) => i.kind === 'item' && i.text === 'Edit preferences');
  if (item && 'id' in item && typeof item.id === 'number') await runMenu(item.id);
}

// ===== PROCESSES =====
export async function setProcessNodes(ids: string[]): Promise<void> {
  if (ids.length === 0) {
    setState({ processIds: [], processFiles: NO_FILES });
    return;
  }
  const answer = await run(call<FilesAnswer>('process.files', { ids }), 'Files to process');
  if (!answer) return;
  const files = Object.fromEntries(Object.entries(answer).map(([type, list]) => [type, toList(list)])) as Record<FileType, string[]>;
  const { processType } = getState();
  // The selected type has no file: select another one
  const type = files[processType].length > 0 ? processType : ((Object.keys(files) as FileType[]).find((t) => files[t].length > 0) ?? processType);
  setState({ processIds: ids, processFiles: files, processType: type });
}

export async function openProcessWindow(): Promise<void> {
  const { processFiles, processType } = getState();
  const files = processFiles[processType];
  setState({ processWindow: { files, processes: null, form: null } });
  const answer = await run(call<{ processes: ProcessInfo[] }>('process.list', { files }), 'Pipeline editor');
  setState((s) => (s.processWindow && answer ? { processWindow: { ...s.processWindow, processes: toList(answer.processes) } } : { processWindow: null }));
}

export async function selectProcess(name: string): Promise<void> {
  const window = getState().processWindow;
  if (!window) return;
  const form = await run(call<ProcessForm>('process.form', { process: name, files: window.files }), 'Pipeline editor');
  if (form) setState((s) => (s.processWindow ? { processWindow: { files: s.processWindow.files, processes: s.processWindow.processes, form } } : {}));
}

export async function runProcess(options: Record<string, unknown>): Promise<void> {
  const window = getState().processWindow;
  if (!window?.form) return;
  const { name, comment } = window.form;
  setState({ processWindow: null });
  const request = call<ProcessResult>('process.run', { process: name, files: window.files, options });
  // Error: the options are not lost. The window is open before the message, to stay behind it.
  request.catch((err) => (err as { identifier?: string }).identifier !== 'BstWeb:OtherProtocol' && setState({ processWindow: { ...window, values: options } }));
  const result = await run(request, comment);
  if (!result) return;
  const errors = toList(result.errors);
  const warnings = toList(result.warnings);
  if (errors.length > 0) notify('error', comment, errors.join('\n'));
  if (warnings.length > 0) notify('warning', comment, warnings.join('\n'));
  if (errors.length === 0) showToast(`${comment}: done, ${result.nOutputs} ${result.nOutputs === 1 ? 'file' : 'files'}`);
  setState((s) => ({ dataRevision: s.dataRevision + 1 }));
}
