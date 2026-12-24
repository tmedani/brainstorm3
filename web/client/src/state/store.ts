// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { create } from 'zustand';
import type {
  ExplorerMode, MenuItem, Progress, Question, SessionInfo, SessionState,
} from '../api/types';
import type { Place } from '../menu/place';
import { EMPTY_TREE, type Tree } from '../tree/model';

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
  /** Names of the searches, first = all the files. Empty: no search */
  searches: string[];
  iSearch: number;

  /** Handles of the figures that are visible, see drawing.ts */
  figures: number[];
  /** Figure in front of the others */
  active: number | null;
  maximized: number | null;
  /** Panels of the main window, windows: the last one is in front */
  roots: Record<string, number>;
  windows: number[];
  popup: { items: MenuItem[]; place: Place } | null;

  question: Question | null;
  progress: Progress | null;
  notices: Notice[];
  text: { title: string; text: string } | null;
  toast: string;
  /** Everything that MATLAB displayed, and if the user looks at it */
  output: string;
  isOutput: boolean;
  /** The window "Display and 3D graphics" is open */
  isDisplay: boolean;
}

/** Nothing is displayed. */
export const NO_FIGURES = { figures: [], active: null, maximized: null, roots: {}, windows: [], popup: null } satisfies Partial<State>;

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
  searches: [],
  iSearch: 0,
  ...NO_FIGURES,
  question: null,
  progress: null,
  notices: [],
  text: null,
  toast: '',
  output: '',
  isOutput: false,
  isDisplay: false,
}));

export const getState = useStore.getState;
export const setState = useStore.setState;
