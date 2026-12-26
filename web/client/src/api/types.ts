// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import type { ActionTime } from './page_time';

// Messages of toolbox/web/bst_web*.m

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
  /** Last click that MATLAB received: "reveal" is not older. See selectNodes() */
  clickTime?: ActionTime;
  mode: ExplorerMode;
  protocols: List<string>;
  iProtocols: List<number>;
  iProtocol: number;
  isReadOnly: boolean;
  /** Open or close all the folders */
  expand: 'all' | 'none' | '';
  searches: List<string>;
  iSearch: number;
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
  isSlider?: boolean;
  /** Items added by the page */
  run?: () => void;
  load?: () => Promise<MenuItem[]>;
}

export interface SessionInfo {
  layout?: LayoutAnswer;
  version: { Name: string; Version: string; Date: string };
  matlab: string;
  isJava: boolean;
}

// ===== FIGURES =====
/** Changes of the figures and of the panels, see bst_web_draw.m */
export interface DrawMessage {
  /** Each message has a number: the messages older than the copy of the page are ignored */
  number: number;
  objects: List<ObjectChange>;
  axes: List<AxesInfo>;
  deleted: List<number>;
  /** Figure in front of the others, 0: none */
  current?: number;
  ui?: UiChanges;
}

export interface ObjectChange {
  h: number;
  type: string;
  parent: number;
  set: Record<string, unknown>;
  children?: List<number>;
  /** Component with the controls */
  panel?: number;
}

/** Values computed by MATLAB from the content of the axes */
export interface AxesInfo {
  h: number;
  xlim: [number, number];
  ylim: [number, number];
  zlim?: [number, number];
  clim: [number, number];
  is3D: boolean;
  camera?: Camera;
  /** What the left button of the mouse does in a 3D view */
  drag?: 'rotate' | 'pan' | 'none' | 'matlab';
  isWheel?: boolean;
  xtick?: List<number>;
  ytick?: List<number>;
  /** Automatic size of the texts, in the units of the property fontunits */
  fontsize?: number;
  /** The labels are divided by 10^n */
  xexponent?: number;
  yexponent?: number;
  xticklabel?: List<string>;
  yticklabel?: List<string>;
}

export interface Camera {
  position: number[];
  target: number[];
  up: number[];
  /** Half of the smallest side of the axes, in the units of the data */
  half: number;
  /** Different scales in the horizontal and in the vertical directions: the content uses all the space. [1 1] = same scale */
  stretch?: [number, number];
}

// ===== PANELS =====
export interface UiChanges {
  roots?: Record<string, number>;
  /** Windows that are visible, the last one is in front */
  windows?: List<number>;
  changed?: List<UiDescription>;
  /** Last action of the user that MATLAB received before, see sendEvent() */
  time?: ActionTime;
}

/** Control of Brainstorm, see bst_web_panel.m. The properties with their default value are not sent. */
export interface UiDescription {
  id: number;
  kind: string;
  text?: string;
  tooltip?: string;
  enabled?: false;
  visible?: false;
  selected?: boolean;
  icon?: string;
  color?: number[];
  background?: number[];
  /** 0: center, 2 or 10: left, 4 or 11: right */
  align?: number;
  size?: [number, number];
  maxSize?: [number, number];
  bold?: boolean;
  border?: { type: string; title: string; insets: number[]; titleColor?: number[]; color?: number[] };
  on?: List<string>;
  layout?: UiLayout;
  position?: UiPosition;
  children?: List<UiDescription>;
  menuBar?: UiDescription;
  // Text
  editable?: boolean;
  columns?: number | List<TableColumn>;
  placeholder?: string;
  isHtml?: boolean;
  // Values
  value?: number;
  min?: number;
  max?: number;
  step?: number;
  isVertical?: boolean;
  isInverted?: boolean;
  isTicks?: boolean;
  tick?: number;
  isIndeterminate?: boolean;
  // Lists
  values?: List<UiItem>;
  index?: number | List<number>;
  edited?: string;
  isMultiple?: boolean;
  isWrap?: boolean;
  /** Item to show */
  reveal?: number;
  renderer?: string;
  rows?: number | List<List<string | boolean>>;
  // Containers
  titles?: List<string>;
  isBottom?: boolean;
  /** Color of the title of each tab */
  colors?: number[][];
  /** Files to process */
  nodes?: List<{ type: string; name: string; file: string; isBad: boolean }>;
  icons?: List<string>;
  weight?: number;
  title?: string;
  isModal?: boolean;
  isGlue?: boolean;
  isHorizontal?: boolean;
}

export interface UiItem {
  text: string;
  type?: string;
  comment?: string;
  color?: number[];
  /** Lists of check boxes: 0 not selected, 1 selected, 2 always selected */
  check?: number;
}

export interface TableColumn {
  title: string;
  width: number;
  editor: 'text' | 'integer' | 'none' | 'array' | 'list' | 'check';
  values?: List<string>;
  isCheck?: boolean;
}

export interface UiLayout {
  type: string;
  gaps?: number[];
  insets?: number[];
  isVertical?: boolean;
  rows?: number;
  cols?: number;
  current?: string;
}

export type UiPosition = string | {
  x: number;
  y: number;
  width: number;
  height: number;
  weightx: number;
  weighty: number;
  fill: number;
  anchor: number;
  insets?: number[];
};

export interface FileQuestion {
  title: string;
  isSave?: boolean;
  isMultiple?: boolean;
  target?: 'files' | 'dirs' | 'files_and_dirs';
  path?: string;
  filters?: List<string>;
  /** First suffix and name of each format */
  suffixes?: List<string>;
  formats?: List<string>;
  iFilter?: number;
}

export interface FileAnswer {
  files: List<string>;
  iFilter: number;
}

export interface Question extends FileQuestion {
  id: number;
  type: 'confirm' | 'question' | 'input' | 'checkbox' | 'radio' | 'combo' | 'color' | 'hotkey' | 'file' | 'picture';
  /** Picture of a figure: number of this figure, pixels of the picture for one pixel of the page */
  figure?: number;
  ratio?: number;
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

export interface FolderAnswer {
  path: string;
  parent: string | null;
  separator: string;
  entries: { name: string; isFolder: boolean }[];
}

export type SessionState = 'connecting' | 'starting' | 'ready' | 'busy' | 'stopped' | 'failed' | 'lost' | 'refused' | 'full';

/** See web/graphics/gui_layout.m */
export interface LayoutAnswer {
  /** TileWindows, WeightWindows, FullArea, None, or the name of a setup */
  manager: string;
  /** The positions replace the ones of the page */
  isSetup: boolean;
  /** Height of the screen of MATLAB: "bottom" is from its last line. The height of the page changes */
  screen: number;
  /** [handle, left, bottom, width, height], in pixels */
  boxes: number[][];
  /** [handle, x, y, width, height], parts of the page */
  weights: number[][];
}

export type ServerEvent =
  | { event: 'ping' }
  | { event: 'state'; state: SessionState; reason: string; log: string }
  | { event: 'log'; text: string; isAll?: boolean }
  | ({ event: 'progress' } & Progress)
  | ({ event: 'question' } & Question)
  | { event: 'question.closed'; id: number }
  | { event: 'message'; level: 'info' | 'warning' | 'error'; title: string; message: string }
  | { event: 'error'; title: string; message: string; details: string }
  | { event: 'text'; title: string; text: string }
  | { event: 'link'; url: string }
  | { event: 'clipboard'; text: string }
  /** tree: sent during a long command, when the page cannot ask for it */
  | { event: 'tree'; revision: number; reveal: string; clickTime?: ActionTime; tree?: TreeAnswer }
  | { event: 'tree.marked'; ids: List<string>; bad: List<string> }
  | { event: 'tree.edit'; id: string }
  | ({ event: 'draw' } & DrawMessage)
  | ({ event: 'layout' } & LayoutAnswer)
  | { event: 'popup'; items: List<MenuItem>; component?: number };
