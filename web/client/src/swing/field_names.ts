// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { plainText } from '../text/parse_label';
import type { Component } from './components';

/** Text before a field, and unit after it. Brainstorm does not link them: they are only at the same place. */
export interface FieldInfo {
  name?: string;
  /** Label with the unit */
  unit?: number;
}

export interface FieldNames {
  fields: Record<number, FieldInfo>;
  /** Label => field: a click on the label goes to the field */
  labels: Record<number, number>;
}

const FIELD = /^(JTextField|JTextArea|JSpinner|JSlider|JComboBox|JList)$/;
const UNIT = /^\(?(k?Hz|m?s|mm|cm|%|[µu]V|fT|samples?)\)?$/;
const SEPARATOR = /^[-–]$/;
/** Panels without any text for these controls: name of the panel, kind of the control */
const NO_LABEL: Record<string, string> = { 'Scout JComboBox': 'Atlas', 'Scout JList': 'Scouts', 'Cluster JList': 'Clusters', 'iEEG JList': 'Contacts' };
export const getDefaultName = (panel: string, kind: string): string => NO_LABEL[`${panel} ${kind}`] ?? panel;

/** Links the labels and the fields of a panel, for the mouse and for the screen readers. */
export function getFieldNames(children: number[], get: (id: number) => Component | undefined): FieldNames {
  const names: FieldNames = { fields: {}, labels: {} };
  let labels: { id: number; text: string }[] = [];
  let fields: number[] = [];
  let previous = -1;
  /** First field of "[ 0 ] - [ 100 ] ms", and then the two fields */
  let start = -1;
  const ranges = new Map<number, number>();
  const set = (id: number, info: FieldInfo) => {
    names.fields[id] = { ...names.fields[id], ...info };
  };
  // Several labels, then as many fields: one label for each field
  const finish = () => {
    fields.forEach((id, i) => {
      const isOneEach = labels.length === fields.length;
      const label = isOneEach ? labels[i] : labels.at(-1);
      if (!label?.text) return;
      const end = ranges.has(id) ? ' (end)' : [...ranges.values()].includes(id) ? ' (start)' : '';
      set(id, { name: label.text.replace(/\s*:$/, '') + end });
      // A list cannot be linked to a label in a page
      if (label.id >= 0 && (isOneEach || i === 0) && get(id)!.kind !== 'JList') names.labels[label.id] = id;
    });
    if (fields.length > 0) labels = [];
    fields = [];
  };
  for (const id of children) {
    const c = get(id);
    if (!c || c.visible === false) continue;
    const text = plainText(c.text ?? '').trim();
    const isCheck = c.kind === 'JCheckBox' || c.kind === 'JRadioButton';
    if (FIELD.test(c.kind) || (isCheck && !text)) {
      if (start >= 0) ranges.set(id, start);
      start = -1;
      fields.push(id);
      previous = id;
    } else if (c.kind === 'JLabel' && UNIT.test(text)) {
      if (previous >= 0) set(previous, { unit: id });
      const first = ranges.get(previous);
      if (first !== undefined) set(first, { unit: id });
      // "Start: Duration: [ 0 ] [ 10 ] s": the text fields just before have the same unit
      for (let i = fields.lastIndexOf(previous) - 1; i >= 0 && get(previous)?.kind === 'JTextField' && get(fields[i]!)?.kind === 'JTextField' && !names.fields[fields[i]!]?.unit; i--) set(fields[i]!, { unit: id });
      previous = -1;
    } else if (c.kind === 'JLabel' && SEPARATOR.test(text)) {
      start = previous;
    // "[x] High-pass: [ 0.5 ] Hz"
    } else if ((c.kind === 'JLabel' && text) || (isCheck && text.endsWith(':'))) {
      finish();
      // The long texts are not names
      labels.push({ id: isCheck ? -1 : id, text: text.length > 60 ? '' : text });
      previous = -1;
    }
  }
  finish();
  return names;
}
