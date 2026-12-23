// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { create } from 'zustand';
import type {
  ExplorerMode, Figure, FileType, ProcessForm, ProcessInfo, Progress, Question, SessionInfo, SessionState,
} from '../api/types';
import { EMPTY_TREE, type Tree } from '../tree/model';

/** Options of the tab "Surface", for each figure. */
export interface SurfaceOptions {
  alpha: number;
  smooth: number;
  isSulci: boolean;
  isEdges: boolean;
  threshold: number;
  dataAlpha: number;
  resect: [number, number, number];
  hemisphere: 'none' | 'left' | 'right' | 'struct';
}

/** Options of the tab "Record", for each figure. */
export interface SignalOptions {
  isColumn: boolean;
  isFlipY: boolean;
  gain: number;
}

export interface Notice {
  id: number;
  level: 'info' | 'warning' | 'error';
  title: string;
  message: string;
  details?: string;
  link?: string;
  /** Instead of the button OK. A click closes the message. */
  buttons?: { text: string; run: () => void }[];
}

export type ToolTab = 'record' | 'filter' | 'surface' | 'scout';

export interface ProcessWindow {
  files: string[];
  processes: ProcessInfo[] | null;
  form: ProcessForm | null;
  /** Values of the form, after an error */
  values?: Record<string, unknown>;
}

export interface Amplitude {
  modality: string;
  units: string;
  max: number;
}

export interface State {
  session: SessionState;
  reason: string;
  log: string;
  info: SessionInfo | null;
  /** The last answer of MATLAB takes more than a few tenths of a second */
  isSlow: boolean;

  tree: Tree;
  opened: ReadonlySet<string>;
  selection: string[];
  editing: string | null;
  mode: ExplorerMode;
  protocols: { index: number; name: string }[];
  iProtocol: number;
  /** Number given by MATLAB to the current protocol */
  context: number;
  isReadOnly: boolean;

  figures: Figure[];
  active: number | null;
  maximized: number | null;
  surfaceOptions: Record<number, SurfaceOptions>;
  signalOptions: Record<number, SignalOptions>;
  isUniform: boolean;
  /** Highest value of each recordings figure, for the uniform scale */
  amplitudes: Record<number, Amplitude>;
  // Shared by all the figures, as on the desktop
  /** Names without spaces */
  selectedChannels: string[];
  timeSelection: [number, number] | null;
  /** Part of the time axis that is visible, null: everything */
  timeZoom: [number, number] | null;
  /** Changes when the values of the figures must be read again */
  dataRevision: number;
  colormapRevision: number;
  /** Global field power of the active recordings, for the time line */
  overview: { figureId: number; start: number; stop: number; power: Float32Array } | null;

  tab: ToolTab;
  processIds: string[];
  processFiles: Record<FileType, string[]>;
  processType: FileType;
  processWindow: ProcessWindow | null;

  question: Question | null;
  progress: Progress | null;
  notices: Notice[];
  text: { title: string; text: string } | null;
  toast: string;
}

/** Nothing is displayed. */
export const NO_FIGURES = {
  figures: [], active: null, maximized: null, overview: null, timeZoom: null, timeSelection: null, surfaceOptions: {}, signalOptions: {}, amplitudes: {},
} satisfies Partial<State>;

export const NO_FILES: Record<FileType, string[]> = { data: [], results: [], timefreq: [], matrix: [] };

export const useStore = create<State>(() => ({
  session: 'connecting',
  reason: '',
  log: '',
  info: null,
  isSlow: false,
  tree: EMPTY_TREE,
  opened: new Set(),
  selection: [],
  editing: null,
  mode: 'StudiesSubj',
  protocols: [],
  iProtocol: 0,
  context: 0,
  isReadOnly: false,
  figures: [],
  active: null,
  maximized: null,
  surfaceOptions: {},
  signalOptions: {},
  isUniform: true,
  amplitudes: {},
  selectedChannels: [],
  timeSelection: null,
  timeZoom: null,
  dataRevision: 0,
  colormapRevision: 0,
  overview: null,
  tab: 'record',
  processIds: [],
  processFiles: NO_FILES,
  processType: 'data',
  processWindow: null,
  question: null,
  progress: null,
  notices: [],
  text: null,
  toast: '',
}));

export const getState = useStore.getState;
export const setState = useStore.setState;
