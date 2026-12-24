// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { toList } from '../api/decode';
import type { TreeAnswer } from '../api/types';

/** Files moved with the mouse */
export const DRAG_TYPE = 'application/x-brainstorm-nodes';
const PAGE = Math.random().toString(36);
/** The numbers of the files are only for this page: another page can show another database. */
export const toDragText = (ids: string[]): string => JSON.stringify({ page: PAGE, ids });
/** Null: files of another page, or something else */
export function readDragText(text: string): string[] | null {
  try {
    const { page, ids } = JSON.parse(text);
    return page === PAGE && Array.isArray(ids) ? ids : null;
  } catch {
    return null;
  }
}

export interface TreeNode {
  id: string;
  type: string;
  name: string;
  file: string;
  parent: TreeNode | null;
  children: TreeNode[];
  isMarked: boolean;
  isBad: boolean;
  /** The files of this folder are not read yet */
  isLazy: boolean;
}

export interface Tree {
  roots: TreeNode[];
  nodes: Map<string, TreeNode>;
}

export const EMPTY_TREE: Tree = { roots: [], nodes: new Map() };

export function buildTree(answer: TreeAnswer): Tree {
  const ids = toList(answer.ids);
  const parents = toList(answer.parents);
  const types = toList(answer.types);
  const names = toList(answer.names);
  const files = toList(answer.files);
  const marked = new Set(toList(answer.marked));
  const bad = new Set(toList(answer.bad));
  const lazy = new Set(toList(answer.lazy));
  const list: TreeNode[] = [];
  const roots: TreeNode[] = [];
  ids.forEach((id, i) => {
    // The parents are always before their children
    const parent = parents[i]! >= 0 ? list[parents[i]!]! : null;
    const node: TreeNode = {
      id, type: types[i]!, name: names[i]!, file: files[i]!, parent, children: [],
      isMarked: marked.has(i), isBad: bad.has(i), isLazy: lazy.has(i),
    };
    list.push(node);
    (parent ? parent.children : roots).push(node);
  });
  return { roots, nodes: new Map(list.map((n) => [n.id, n])) };
}

export interface TreeRow {
  node: TreeNode;
  depth: number;
  hasChildren: boolean;
  isOpen: boolean;
  isLast: boolean;
  /** For each level on the left: does the vertical line continue? */
  lines: boolean[];
}

/** Rows that are visible, from top to bottom. */
export function getRows(tree: Tree, opened: ReadonlySet<string>): TreeRow[] {
  const rows: TreeRow[] = [];
  const add = (nodes: TreeNode[], depth: number, lines: boolean[]) => {
    nodes.forEach((node, i) => {
      const isLast = i === nodes.length - 1;
      const hasChildren = node.children.length > 0;
      const isOpen = hasChildren && opened.has(node.id);
      rows.push({ node, depth, hasChildren, isOpen, isLast, lines });
      if (isOpen) add(node.children, depth + 1, depth === 0 ? lines : [...lines, !isLast]);
    });
  };
  add(tree.roots, 0, []);
  return rows;
}

/** Folders to open to see a node. */
export function getAncestors(node: TreeNode): string[] {
  const ids: string[] = [];
  for (let p = node.parent; p; p = p.parent) ids.push(p.id);
  return ids;
}

// Types that can be selected together: same groups as in panel_protocols.m
const GROUPS: Record<string, string> = {
  cortex: 'surface', scalp: 'surface', innerskull: 'surface', outerskull: 'surface', other: 'surface',
  results: 'results', link: 'results',
};
const getGroup = (type: string) => GROUPS[type] ?? type;

/** Several nodes can be selected only if they have the same type. If not, only the last one is kept. */
export function restrictSelection(nodes: TreeNode[], last: TreeNode): TreeNode[] {
  return nodes.every((n) => getGroup(n.type) === getGroup(last.type)) ? nodes : [last];
}

const ICONS: Record<string, string> = {
  subjectdb: 'iconSubjectDB', subject: 'iconSubject', anatomy: 'iconMri', volatlas: 'iconMriAtlas', volct: 'iconCt', volpet: 'iconPet',
  surface: 'iconSurface', other: 'iconSurface', scalp: 'iconScalp', cortex: 'iconCortex', outerskull: 'iconOuterSkull',
  innerskull: 'iconInnerSkull', fibers: 'iconFibers', fem: 'iconFem', studydbsubj: 'iconStudyDBSubj', studydbcond: 'iconStudyDBCond',
  study: 'iconStudy', studysubject: 'iconSubject', channel: 'iconChannel', headmodel: 'iconHeadModel', data: 'iconEeg',
  datalist: 'iconEegList', rawdata: 'iconRawData', spike: 'iconSpikeSorting', results: 'iconResult', kernel: 'iconResultKernel',
  link: 'iconResultLink', defaultstudy: 'iconDefaultStudy', image: 'iconImage', video: 'iconVideo', noisecov: 'iconNoiseCov',
  ndatacov: 'iconNoiseCov', dipoles: 'iconDipoles', spectrum: 'iconSpectrum', matrix: 'iconMatrix', matrixlist: 'iconMatrixList',
  pdata: 'iconPData', presults: 'iconPResult', pspectrum: 'iconPSpectrum', pmatrix: 'iconPMatrix',
};

/** Same icons as BstCellRenderer.java */
export function getNodeIcon(node: TreeNode, isOpen: boolean): string | null {
  switch (node.type) {
    case 'folder':
    case 'condition':
      return isOpen ? 'iconFolderOpen' : 'iconFolderClose';
    case 'rawcondition':
      return isOpen ? 'iconRawFolderOpen' : 'iconRawFolderClose';
    case 'loading':
    case 'defaultanat':
      return null;
    case 'timefreq':
    case 'ptimefreq': {
      const isStat = node.type === 'ptimefreq';
      const kind = /_connectn/.test(node.file) ? 'ConnectN' : /_connect1/.test(node.file) ? 'Connect1'
        : /_d?pac/.test(node.file) ? 'Pac' : /_hilbert/.test(node.file) ? 'Hilbert' : 'Timefreq';
      return `icon${isStat ? 'P' : ''}${kind}`;
    }
    default:
      return ICONS[node.type] ?? 'iconObject';
  }
}

const CATEGORIES = new Set(['subject', 'study', 'studysubject', 'condition', 'rawcondition', 'defaultstudy']);

export interface NodeStyle {
  text: string;
  isItalic: boolean;
  isUnderlined: boolean;
  isGreen: boolean;
}

/** Same text style as BstCellRenderer.java */
export function getNodeStyle(node: TreeNode): NodeStyle {
  const isSpecial = node.name.startsWith('(');
  const isCategory = CATEGORIES.has(node.type);
  return {
    text: isSpecial ? node.name.replace(/[()]/g, '') : node.name,
    isItalic: isSpecial,
    isUnderlined: node.isMarked && isCategory,
    isGreen: node.isMarked && !isCategory,
  };
}

// Same types as in TreeDragTransferHandler.java
const MOVED = new Set(['data', 'datalist', 'results', 'kernel', 'timefreq', 'matrix', 'matrixlist', 'dipoles', 'channel', 'noisecov', 'ndatacov', 'headmodel', 'tess', 'other', 'cortex', 'innerskull', 'outerskull', 'scalp', 'anatomy']);
const FOLDERS = new Set(['defaultanat', 'study', 'studysubject', 'defaultstudy', 'condition', 'rawcondition', 'subject', 'folder']);

/** Files moved with the mouse to a folder: not possible to the folder that already contains them */
export function canMove(sources: TreeNode[], target: TreeNode): boolean {
  const getFolder = (node: TreeNode | null): TreeNode | null => (!node || FOLDERS.has(node.type) ? node : getFolder(node.parent));
  return sources.length > 0 && MOVED.has(sources[0]!.type) && FOLDERS.has(target.type) && sources.every((node) => getFolder(node) !== target);
}

export function canRename(node: TreeNode): boolean {
  return !node.name.startsWith('(') && !['subjectdb', 'studydbsubj', 'studydbcond', 'loading'].includes(node.type);
}
