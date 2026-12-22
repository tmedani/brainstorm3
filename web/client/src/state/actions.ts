// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { call, listen, readKey } from '../api/connection';
import { BrainstormError, toList } from '../api/decode';
import type {
  Colormap, ExplorerMode, Figure, FilesAnswer, FileType, ProcessForm, ProcessInfo, ProcessResult, ServerEvent, SessionInfo,
  SurfaceAnswer, TreeAnswer,
} from '../api/types';
import { getTimeWindow } from '../figures/time';
import { buildTree, EMPTY_TREE, getAncestors } from '../tree/model';
import { getState, NO_FILES, setState, type Notice, type SignalOptions, type SurfaceOptions } from './store';
import { resetTime } from './time';

// ===== MESSAGES =====
let lastNotice = 0;

export function notify(level: Notice['level'], title: string, message: string, details = ''): void {
  setState((s) => ({ notices: [...s.notices, { id: ++lastNotice, level, title, message, details }] }));
}

export function closeNotice(id: number): void {
  setState((s) => ({ notices: s.notices.filter((n) => n.id !== id) }));
}

let toastTimer = 0;
export function showToast(toast: string): void {
  setState({ toast });
  clearTimeout(toastTimer);
  toastTimer = window.setTimeout(() => setState({ toast: '' }), 5000);
}

/** Runs a command, and displays its error. */
export async function run<T>(promise: Promise<T>, title = 'Brainstorm'): Promise<T | undefined> {
  try {
    return await promise;
  } catch (err) {
    // A page without connection has its own message
    if (!(err instanceof BrainstormError)) console.error(err);
    const id = err instanceof BrainstormError ? err.identifier : '';
    if (id !== 'BstWeb:Lost' && id !== 'BstWeb:Stopped') notify('error', title, (err as Error).message);
    return undefined;
  }
}

// ===== SESSION =====
export async function start(): Promise<void> {
  const hasKey = await readKey().catch(() => false);
  if (!hasKey) {
    setState({ session: 'refused' });
    return;
  }
  void listen(receive, (isRefused) => setState({ session: isRefused ? 'refused' : 'lost', progress: null, question: null }));
}

let slowTimer = 0;

function receive(event: ServerEvent): void {
  switch (event.event) {
    case 'state': {
      const wasOpen = getState().info !== null && !['lost', 'stopped', 'failed', 'starting'].includes(getState().session);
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
    case 'tree':
      void refreshTree();
      break;
    case 'tree.marked': {
      const marked = new Set(toList(event.ids));
      setState((s) => {
        const nodes = s.tree.nodes;
        for (const node of nodes.values()) node.isMarked = marked.has(node.id);
        return { tree: { ...s.tree } };
      });
      break;
    }
    case 'tree.edit':
      setState({ editing: event.id });
      break;
    case 'figure':
      addFigure(event.figure);
      break;
    case 'figures.closed':
      setState({ figures: [], active: null, maximized: null, overview: null });
      break;
    case 'colormaps':
      colormaps.clear();
      setState((s) => ({ colormapRevision: s.colormapRevision + 1 }));
      break;
    default:
      break;
  }
}

function closeSession(): void {
  surfaces.clear();
  colormaps.clear();
  setState({
    info: null, tree: EMPTY_TREE, selection: [], figures: [], active: null, maximized: null, overview: null, progress: null, question: null,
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
    setState({ info, figures: [] });
    await refreshTree();
    for (const figure of toList(info.figures)) addFigure(figure);
  } catch (err) {
    console.error(err);
  } finally {
    isOpening = false;
  }
}

// ===== DATABASE EXPLORER =====
let treeRequest: Promise<void> | null = null;
let isTreeOld = false;

/** Several changes at the same time: the tree is read only once. */
export function refreshTree(): Promise<void> {
  isTreeOld = true;
  treeRequest ??= (async () => {
    while (isTreeOld) {
      isTreeOld = false;
      const answer = await call<TreeAnswer>('tree.get');
      const tree = buildTree(answer);
      const names = toList(answer.protocols);
      const { opened, selection, iProtocol, mode, figures } = getState();
      const isRemoved = figures.length > 0 && [...getState().tree.nodes.values()].some((n) => n.file !== '' && !tree.nodes.has(n.id));
      const isOther = iProtocol !== answer.iProtocol || mode !== answer.mode;
      const next = new Set(isOther ? [] : [...opened].filter((id) => tree.nodes.has(id)));
      for (const root of tree.roots) next.add(root.id);
      const reveal = answer.reveal ? tree.nodes.get(answer.reveal) : undefined;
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
        protocols: toList(answer.iProtocols).map((index, i) => ({ index, name: names[i]! })),
        ...(iProtocol !== answer.iProtocol ? { processIds: [], processFiles: NO_FILES } : {}),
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
  if (getState().figures.length > 0) setState((s) => ({ dataRevision: s.dataRevision + 1 }));
}

// ===== FIGURES =====
function getSurfaceOptions(figure: Figure): SurfaceOptions {
  return {
    alpha: figure.surfAlpha ?? 0,
    smooth: figure.smooth ?? 0,
    isSulci: figure.showSulci ?? false,
    isEdges: false,
    threshold: figure.dataThreshold ?? 0.5,
    dataAlpha: figure.dataAlpha ?? 0,
    resect: [0, 0, 0],
    hemisphere: 'none',
  };
}

function addFigure(figure: Figure): void {
  const { figures, surfaceOptions, signalOptions, info, maximized } = getState();
  const hadTime = getTimeWindow(figures) !== null;
  const isOpen = figures.some((f) => f.id === figure.id);
  const next = isOpen ? figures.map((f) => (f.id === figure.id ? figure : f)) : [...figures, figure];
  setState({
    figures: next,
    active: figure.id,
    maximized: maximized === null ? null : figure.id,
    tab: figure.kind === 'surface' ? 'surface' : 'record',
    surfaceOptions: figure.kind === 'surface' && !isOpen ? { ...surfaceOptions, [figure.id]: getSurfaceOptions(figure) } : surfaceOptions,
    signalOptions: figure.kind === 'timeseries' && !isOpen
      ? { ...signalOptions, [figure.id]: { isColumn: info?.displayMode === 'column', isFlipY: info?.isFlipY ?? false, gain: 1, zoom: null } }
      : signalOptions,
  });
  const window = getTimeWindow(next);
  if (!hadTime && window) resetTime(window);
}

export function closeFigure(id: number): void {
  setState((s) => {
    const figures = s.figures.filter((f) => f.id !== id);
    return {
      figures,
      active: s.active === id ? (figures.at(-1)?.id ?? null) : s.active,
      maximized: s.maximized === id ? null : s.maximized,
      overview: s.overview?.figureId === id ? null : s.overview,
    };
  });
  void call('figure.close', { id }).catch(() => {});
}

export function setSurfaceOptions(id: number, options: Partial<SurfaceOptions>): void {
  setState((s) => ({ surfaceOptions: { ...s.surfaceOptions, [id]: { ...s.surfaceOptions[id]!, ...options } } }));
}

export function setSignalOptions(id: number, options: Partial<SignalOptions>): void {
  setState((s) => ({ signalOptions: { ...s.signalOptions, [id]: { ...s.signalOptions[id]!, ...options } } }));
}

/** New values of a figure (page of a continuous file, units). */
export function updateFigure(figure: Figure): void {
  setState((s) => ({ figures: s.figures.map((f) => (f.id === figure.id ? { ...f, ...figure } : f)) }));
}

/** Other page of a continuous file: all the figures of this file change together. */
export async function setPage(start: number): Promise<void> {
  const figure = getState().figures.find((f) => f.isRaw);
  if (!figure) return;
  const page = await run(call<{ timeStart: number; timeStop: number }>('figure.page', { id: figure.id, start }), 'Continuous file');
  if (page) setState((s) => ({ figures: s.figures.map((f) => (f.isRaw ? { ...f, ...page } : f)) }));
}

/** Next and previous pages: 90 % of the page, as on the desktop. */
export function movePage(ratio: number): void {
  const window = getTimeWindow(getState().figures);
  if (window?.isRaw) void setPage(window.start + ratio * (window.stop - window.start));
}

export const unloadAll = () => run(call('memory.unload'), 'Close all figures');

// ===== SURFACES AND COLORMAPS =====
const surfaces = new Map<string, Promise<SurfaceAnswer>>();
const colormaps = new Map<string, Promise<Colormap>>();

function getOnce<T>(cache: Map<string, Promise<T>>, name: string, load: () => Promise<T>): Promise<T> {
  let promise = cache.get(name);
  if (!promise) {
    promise = load();
    cache.set(name, promise);
    promise.catch(() => cache.delete(name));
  }
  return promise;
}

export const getSurface = (file: string) => getOnce(surfaces, file, () => call<SurfaceAnswer>('surface.get', { file }));
export const getColormap = (type: string) => getOnce(colormaps, type, () => call<Colormap>('colormap.get', { type }));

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
  if (files.length === 0) {
    notify('info', 'Process1', 'Drag the files to process from the database explorer to the box "Files to process".');
    return;
  }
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
  request.catch(() => setState({ processWindow: { ...window, values: options } }));
  const result = await run(request, comment);
  if (!result) return;
  const errors = toList(result.errors);
  const warnings = toList(result.warnings);
  if (errors.length > 0) notify('error', comment, errors.join('\n'));
  if (warnings.length > 0) notify('warning', comment, warnings.join('\n'));
  if (errors.length === 0) showToast(`${comment}: done, ${result.nOutputs} ${result.nOutputs === 1 ? 'file' : 'files'}`);
  setState((s) => ({ dataRevision: s.dataRevision + 1 }));
}
