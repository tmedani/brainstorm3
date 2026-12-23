// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import type { MatlabArray } from './decode';

// Messages of toolbox/web/bst_web*.m

export interface Figure {
  id: number;
  kind: 'timeseries' | 'surface';
  title: string;
  file: string;
  dataFile: string;
  surfaceFile: string;
  modality: string;
  /** Protocol of this figure */
  context?: number;
  isStatic: boolean;
  isRaw: boolean;
  nTime: number;
  timeStart: number;
  timeStop: number;
  fullStart: number;
  fullStop: number;
  factor: number;
  units: string;
  /** Display options kept by MATLAB: empty for a new figure */
  view?: object;
  // Only for the surfaces
  surfaceType?: string;
  nVertices?: number;
  nFaces?: number;
  surfAlpha?: number;
  /** RGB of the sulci, then of the gyri */
  anatomyColor?: [number[], number[]];
  showSulci?: boolean;
  smooth?: number;
  dataThreshold?: number;
  dataAlpha?: number;
  dataMinMax?: [number, number] | [];
  colormapType?: string;
  viewRotation?: number[][];
}

export interface TimeseriesAnswer {
  figure: Figure;
  channels: string | string[];
  isGFP: boolean;
  values: MatlabArray<Float32Array>;
}

/** Limits and units of a source map. In a continuous file, the limits are different for each page. */
export interface MapScale {
  dataMinMax: [number, number];
  factor: number;
  units: string;
}

export interface MapAnswer extends MapScale {
  first: number;
  last: number;
  values: MatlabArray<Float32Array>;
  /** One value for each scout: a scout can be covered by another one, but its value counts for the limits of the colormap */
  scouts?: MatlabArray<Float32Array>;
}

export interface SurfaceAnswer {
  file: string;
  vertices: MatlabArray<Float32Array>;
  faces: MatlabArray<Uint32Array>;
  sulci: MatlabArray<Uint8Array>;
  /** 1: left, 2: right, 0: unknown */
  hemisphere: MatlabArray<Uint8Array>;
}

export interface Colormap {
  type: string;
  name: string;
  isAbsoluteValues: boolean;
  isRealMin: boolean;
  maxMode: string;
  minValue: number | null;
  maxValue: number | null;
  displayColorbar: boolean;
  colors: MatlabArray<Float32Array>;
}

export type List<T> = T | T[];

export interface TreeAnswer {
  revision: number;
  context: number;
  ids: List<string>;
  parents: List<number>;
  types: List<string>;
  names: List<string>;
  files: List<string>;
  marked: List<number>;
  bad: List<number>;
  lazy: List<number>;
  selected: List<string>;
  reveal: string;
  mode: ExplorerMode;
  protocols: List<string>;
  iProtocols: List<number>;
  iProtocol: number;
  isReadOnly: boolean;
}
export type ExplorerMode = 'Subjects' | 'StudiesSubj' | 'StudiesCond';

export interface MenuItem {
  kind: 'item' | 'check' | 'menu' | 'separator' | 'spinner';
  id?: number;
  text?: string;
  enabled?: boolean;
  icon?: string;
  tooltip?: string;
  color?: number[];
  shortcut?: string;
  isRadio?: boolean;
  checked?: boolean;
  items?: MenuItem[];
  value?: number;
  min?: number;
  max?: number;
  step?: number;
  /** Items added by the page */
  run?: () => void;
  load?: () => Promise<MenuItem[]>;
}

export interface SessionInfo {
  version: { Name: string; Version: string; Date: string };
  matlab: string;
  isJava: boolean;
  isFlipY: boolean;
  isZeroLine: boolean;
  displayMode: string;
  isUniform: boolean;
  link: LinkState;
  figures: Figure[];
}

/** State shared by all the figures. Empty lists: not defined */
export interface LinkState {
  time: number | [];
  page: List<number>;
  channels: List<string>;
}

/** The value of a list of choices is an index, first = 1 */
export type FormField = { name: string; label: string; help?: string } & (
  | { kind: 'section' }
  | { kind: 'text'; value: string }
  | { kind: 'path'; value: string; target: 'files' | 'dirs' }
  | { kind: 'check'; value: boolean }
  | { kind: 'radio' | 'select'; choices: List<string>; value: number }
);

export interface FileQuestion {
  title: string;
  isSave?: boolean;
  isMultiple?: boolean;
  target?: 'files' | 'dirs' | 'files_and_dirs';
  path?: string;
  filters?: List<string>;
  iFilter?: number;
}

export interface FileAnswer {
  files: List<string>;
  iFilter: number;
}

export interface Question extends FileQuestion {
  id: number;
  type: 'confirm' | 'question' | 'input' | 'checkbox' | 'radio' | 'combo' | 'color' | 'hotkey' | 'file' | 'form';
  fields?: List<FormField>;
  message?: string;
  labels?: List<string>;
  buttons?: List<string>;
  default?: string | number;
  values?: List<string>;
  choices?: List<string>;
  selected?: List<boolean>;
}

export interface Progress {
  isVisible: boolean;
  title: string;
  text: string;
  start: number;
  stop: number;
  value: number;
}

export type FileType = 'data' | 'results' | 'timefreq' | 'matrix';
export type FilesAnswer = Record<FileType, List<string>>;

export interface ProcessInfo {
  name: string;
  comment: string;
  group: List<string>;
  index: number;
  isSeparator: boolean;
  /** Why this process cannot be used. Empty: it can be used. */
  reason: string;
  path?: string;
}

export interface ProcessOption {
  name: string;
  kind: 'label' | 'separator' | 'text' | 'textarea' | 'value' | 'range' | 'checkbox' | 'radio' | 'radioline' | 'select' | 'list' | 'button' | 'names' | 'file' | 'unsupported';
  choices?: List<string>;
  dialog?: FileQuestion;
  group: 'input' | 'process' | 'output';
  comment: string;
  class: string;
  controller: string | Record<string, string> | [];
  value?: unknown;
  units?: string;
  hasAll?: boolean;
  isAll?: boolean;
  labels?: List<string>;
  values?: List<string | number>;
}

export interface ProcessForm {
  name: string;
  comment: string;
  help: string;
  options: List<ProcessOption>;
}

export interface ProcessResult {
  nOutputs: number;
  errors: List<string>;
  warnings: List<string>;
}

export interface FolderAnswer {
  path: string;
  parent: string | null;
  separator: string;
  entries: { name: string; isFolder: boolean }[];
}

export type SessionState = 'connecting' | 'starting' | 'ready' | 'busy' | 'stopped' | 'failed' | 'lost' | 'refused' | 'full';

export type ServerEvent =
  | { event: 'ping' }
  | { event: 'state'; state: SessionState; reason: string; log: string }
  | ({ event: 'progress' } & Progress)
  | ({ event: 'question' } & Question)
  | { event: 'question.closed'; id: number }
  | { event: 'message'; level: 'info' | 'warning' | 'error'; title: string; message: string }
  | { event: 'error'; title: string; message: string; details: string }
  | { event: 'text'; title: string; text: string }
  | { event: 'link'; url: string }
  | { event: 'clipboard'; text: string }
  | { event: 'tree'; revision: number; reveal: string }
  | { event: 'tree.marked'; ids: List<string>; bad: List<string> }
  | { event: 'tree.edit'; id: string }
  | { event: 'process.add'; ids: List<string> }
  | { event: 'process.reset' }
  | { event: 'figure'; figure: Figure; time: number | []; isFront: boolean }
  | { event: 'figure.closed'; id: number }
  | { event: 'figures.closed' }
  | { event: 'colormaps' }
  | { event: 'data'; file: string }
  | ({ event: 'sync' } & LinkState);
