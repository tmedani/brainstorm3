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

/** Links the labels and the fields of a panel, for the mouse and for the screen readers. */
export function getFieldNames(children: number[], get: (id: number) => Component | undefined): FieldNames {
  const names: FieldNames = { fields: {}, labels: {} };
  let labels: { id: number; text: string }[] = [];
  let fields: number[] = [];
  // Several labels, then as many fields: one label for each field
  const finish = () => {
    fields.forEach((id, i) => {
      const isOneEach = labels.length === fields.length;
      const label = isOneEach ? labels[i] : labels.at(-1);
      if (!label?.text) return;
      names.fields[id] = { ...names.fields[id], name: label.text.replace(/\s*:$/, '') };
      if (label.id >= 0 && (isOneEach || i === 0)) names.labels[label.id] = id;
    });
    if (fields.length > 0) labels = [];
    fields = [];
  };
  let previous = -1;
  for (const id of children) {
    const c = get(id);
    if (!c || c.visible === false) continue;
    const text = plainText(c.text ?? '').trim();
    const isCheck = c.kind === 'JCheckBox' || c.kind === 'JRadioButton';
    if (FIELD.test(c.kind) || (isCheck && !text)) {
      fields.push(id);
      previous = id;
    } else if (c.kind === 'JLabel' && UNIT.test(text)) {
      if (previous >= 0) names.fields[previous] = { ...names.fields[previous], unit: id };
      previous = -1;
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
