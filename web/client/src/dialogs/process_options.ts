// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { toList } from '../api/decode';
import type { List, ProcessOption } from '../api/types';

export type OptionValues = Record<string, unknown>;

export interface FileValue {
  files: string[];
  iFilter: number;
}

export interface RangeValue {
  isAll: boolean;
  start: string;
  stop: string;
}

/** Values of the form when it is opened. */
export function getValues(options: ProcessOption[]): OptionValues {
  const values: OptionValues = {};
  for (const o of options) {
    if (['label', 'separator', 'button', 'unsupported'].includes(o.kind)) continue;
    if (o.kind === 'range') {
      const [start = '', stop = ''] = toList(o.value as string[]);
      values[o.name] = { isAll: o.isAll ?? false, start, stop } satisfies RangeValue;
    } else if (o.kind === 'file') {
      const value = o.value as { files: List<string>; iFilter: number };
      values[o.name] = { files: toList(value.files), iFilter: value.iFilter } satisfies FileValue;
    } else if (o.kind === 'list') values[o.name] = toList(o.value as string[]);
    else values[o.name] = o.value ?? '';
  }
  return values;
}

/** Classes of options that are not available with the current values: same rules as in panel_process_select.m */
export function getDisabledClasses(options: ProcessOption[], values: OptionValues): Set<string> {
  const disabled = new Set<string>();
  for (let size = -1; size !== disabled.size;) {
    size = disabled.size;
    for (const o of options) {
      const isOff = o.class !== '' && disabled.has(o.class.toLowerCase());
      const { controller } = o;
      if (typeof controller === 'string') {
        if (controller && (isOff || !values[o.name])) disabled.add(controller.toLowerCase());
      } else if (!Array.isArray(controller) && controller) {
        const current = controller[String(values[o.name])];
        for (const name of Object.values(controller)) if (name && (isOff || name !== current)) disabled.add(name.toLowerCase());
      }
    }
  }
  return disabled;
}
