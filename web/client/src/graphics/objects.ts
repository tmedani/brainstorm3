// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { toList, type MatlabArray } from '../api/decode';
import type { AxesInfo, DrawMessage, ObjectChange } from '../api/types';

/** Properties that MATLAB does not send: same values as in web/graphics/bst_web_defaults.m */
const FACES = {
  cdatamapping: 'scaled', facecolor: [0, 0, 0], edgecolor: [0, 0, 0], facealpha: 1, edgealpha: 1, alphadatamapping: 'scaled',
  facelighting: 'none', edgelighting: 'none', backfacelighting: 'reverselit',
  ambientstrength: 0.3, diffusestrength: 0.6, specularstrength: 0.9, specularexponent: 10, specularcolorreflectance: 1,
  linestyle: '-', linewidth: 0.5, marker: 'none', markersize: 6, markeredgecolor: 'auto', markerfacecolor: 'none',
};
const TEXT = { fontsize: 10, fontunits: 'points', fontweight: 'normal', fontangle: 'normal' };
const DARK = [0.15, 0.15, 0.15];
const LIGHT = [0.94, 0.94, 0.94];
const DEFAULTS: Record<string, Record<string, unknown>> = {
  figure: { position: [100, 100, 560, 420], color: LIGHT, name: '', pointer: 'arrow' },
  axes: {
    position: [0.13, 0.11, 0.775, 0.815], units: 'normalized', color: [1, 1, 1], box: 'off', layer: 'bottom',
    xdir: 'normal', ydir: 'normal', xscale: 'linear', yscale: 'linear', xcolor: DARK, ycolor: DARK,
    xaxislocation: 'bottom', yaxislocation: 'left', xgrid: 'off', ygrid: 'off', xminorgrid: 'off', yminorgrid: 'off', gridcolor: DARK, gridalpha: 0.15,
    ticklength: [0.01, 0.025], tickdir: 'in', linewidth: 0.5, ...TEXT, dataaspectratio: [1, 1, 1], dataaspectratiomode: 'auto',
    ambientlightcolor: [1, 1, 1], ticklabelinterpreter: 'tex',
  },
  line: {
    xdata: [0, 1], ydata: [0, 1], zdata: [], color: [0, 0.447, 0.741], linestyle: '-', linewidth: 0.5, marker: 'none', markersize: 6,
    markeredgecolor: 'auto', markerfacecolor: 'none',
  },
  patch: FACES,
  surface: { ...FACES, facecolor: 'flat', alphadata: 1 },
  image: { xdata: [1, 1], ydata: [1, 1], cdatamapping: 'direct', alphadata: 1 },
  text: {
    string: '', position: [0, 0, 0], units: 'data', color: [0, 0, 0], ...TEXT, horizontalalignment: 'left', verticalalignment: 'middle', rotation: 0,
    interpreter: 'tex', backgroundcolor: 'none', edgecolor: 'none', margin: 3,
  },
  light: { position: [1, 0, 1], style: 'infinite', color: [1, 1, 1] },
  rectangle: { position: [0, 0, 1, 1], curvature: [0, 0], facecolor: 'none', edgecolor: [0, 0, 0], linewidth: 0.5, linestyle: '-' },
  uipanel: { position: [0, 0, 1, 1], units: 'normalized', backgroundcolor: LIGHT, title: '' },
  uicontrol: {
    position: [20, 20, 60, 20], units: 'pixels', style: 'pushbutton', string: '', value: 0, min: 0, max: 1, backgroundcolor: LIGHT,
    foregroundcolor: [0, 0, 0], horizontalalignment: 'center', enable: 'on', ...TEXT, fontsize: 8, tooltip: '', tooltipstring: '',
  },
  uitoggletool: { state: 'off', enable: 'on', icon: '', tooltip: '', tooltipstring: '', separator: 'off' },
  uipushtool: { enable: 'on', icon: '', tooltip: '', tooltipstring: '', separator: 'off' },
  hgjavacomponent: { position: [20, 20, 60, 20], units: 'pixels' },
  legend: {
    position: [0, 0, 0.1, 0.1], units: 'normalized', string: [], plotchildren: [], location: 'northeast', orientation: 'vertical', interpreter: 'tex',
    textcolor: [0, 0, 0], color: [1, 1, 1], edgecolor: DARK, box: 'on', ...TEXT, fontsize: 9, numcolumns: 1,
  },
};
const COMMON: Record<string, unknown> = { visible: 'on', hittest: 'on', pickableparts: 'visible', clipping: 'on', tag: '' };

/** Versions are unique in the page: after a complete reading (lost connection), an object with the same handle
 * must not have a version that the pictures and the 3D items already know */
let lastVersion = 0;

/** Copy of one graphic object of MATLAB. */
export class GraphicObject {
  /** The first one is in front of the others */
  children: number[] = [];
  props: Record<string, unknown> = {};
  panel = 0;
  axes: AxesInfo | null = null;
  /** Changes with the properties: the pictures and the memory of the graphics card are updated only when it is needed */
  version = 0;
  private readonly defaults: Record<string, unknown>;

  constructor(readonly h: number, readonly type: string, public parent: number) {
    this.defaults = DEFAULTS[type] ?? COMMON;
  }

  get(name: string): unknown {
    return this.props[name] ?? this.defaults[name] ?? COMMON[name];
  }
  num(name: string): number {
    const value = this.get(name);
    return typeof value === 'number' ? value : Array.isArray(value) && typeof value[0] === 'number' ? value[0] : 0;
  }
  str(name: string): string {
    const value = this.get(name);
    return typeof value === 'string' ? value : '';
  }
  list(name: string): number[] {
    const value = this.get(name);
    if (typeof value === 'number') return [value];
    return Array.isArray(value) ? value : [];
  }
  /** Color, or null for the names ("none", "flat"...) */
  rgb(name: string): number[] | null {
    const value = this.get(name);
    return Array.isArray(value) && value.length === 3 ? value : null;
  }
  /** Values that can be sent as a list, as one number or in binary. Undefined: empty */
  array(name: string): MatlabArray | undefined {
    const value = this.get(name);
    if (typeof value === 'number') return { rows: 1, columns: 1, pages: 1, values: new Float64Array([value]) };
    if (Array.isArray(value)) return value.length === 0 ? undefined : { rows: 1, columns: value.length, pages: 1, values: Float64Array.from(value) };
    return value && typeof value === 'object' && 'values' in value ? (value as MatlabArray) : undefined;
  }
  get isVisible(): boolean {
    return this.get('visible') !== 'off';
  }
}

/** All the figures, same objects as in MATLAB. */
export class Graphics {
  readonly objects = new Map<number, GraphicObject>();
  /** The last one is the most recent */
  figures: number[] = [];
  current = 0;
  private number = -1;

  get(h: number): GraphicObject | undefined {
    return this.objects.get(h);
  }

  /** Everything, for a new page. */
  load(message: DrawMessage): void {
    this.clear();
    this.number = message.number - 1;
    this.apply(message);
  }

  clear(): void {
    this.objects.clear();
    this.figures = [];
    this.current = 0;
    this.number = -1;
  }

  /** @returns Figures that changed. Null: message older than the copy of the page */
  apply(message: DrawMessage): Set<number> | null {
    if (message.number <= this.number) return null;
    this.number = message.number;
    const changed = new Set<number>();
    const addFigure = (object: GraphicObject | undefined) => {
      const figure = object && this.getParent(object, 'figure');
      if (figure) changed.add(figure.h);
    };
    for (const h of toList(message.deleted)) {
      const object = this.objects.get(h);
      addFigure(object);
      if (object) this.remove(object);
    }
    const list = toList(message.objects);
    for (const change of list) this.update(change);
    for (const change of list) {
      // The order of the objects is known when all of them exist
      const object = this.objects.get(change.h)!;
      if (change.children !== undefined) {
        const children = new Set(object.children);
        object.children = toList(change.children).filter((h) => children.delete(h));
        object.children.unshift(...children);
      }
      addFigure(object);
    }
    for (const info of toList(message.axes)) {
      const object = this.objects.get(info.h);
      if (!object) continue;
      object.axes = { ...info, xtick: toList(info.xtick), ytick: toList(info.ytick), xticklabel: toList(info.xticklabel), yticklabel: toList(info.yticklabel) };
      object.version = ++lastVersion;
      addFigure(object);
    }
    // New limits or new label
    const axes = new Set([...toList(message.axes).map((info) => info.h), ...list.map((change) => (change.type === 'axes' ? change.h : change.parent))]);
    for (const h of axes) this.setFontSize(this.objects.get(h));
    if (message.current !== undefined) this.current = message.current;
    return changed;
  }

  /** Same as in MATLAB: the title and the labels are 10 % larger than the texts of the axes, until they have their own size */
  private setFontSize(axes: GraphicObject | undefined): void {
    const size = axes?.axes?.fontsize;
    if (!axes || size === undefined) return;
    axes.props['fontsize'] = size;
    for (const name of ['title', 'xlabel', 'ylabel', 'zlabel']) {
      const label = this.objects.get(axes.props[name] as number);
      if (!label || label.str('fontsizemode') === 'manual' || label.props['fontsize'] === 1.1 * size) continue;
      label.props['fontsize'] = 1.1 * size;
      label.version = ++lastVersion;
    }
  }

  private update({ h, type, parent, set, panel }: ObjectChange): void {
    let object = this.objects.get(h);
    if (!object) {
      object = new GraphicObject(h, type, parent);
      this.objects.set(h, object);
      if (type === 'figure') this.figures.push(h);
      else this.objects.get(parent)?.children.unshift(h);
    } else if (object.parent !== parent) {
      const old = this.objects.get(object.parent);
      if (old) old.children = old.children.filter((c) => c !== h);
      object.parent = parent;
      this.objects.get(parent)?.children.unshift(h);
    }
    Object.assign(object.props, set);
    if (panel !== undefined) object.panel = panel;
    object.version = ++lastVersion;
  }

  private remove(object: GraphicObject): void {
    for (const h of object.children) {
      const child = this.objects.get(h);
      if (child) this.remove(child);
    }
    this.objects.delete(object.h);
    if (object.type === 'figure') this.figures = this.figures.filter((h) => h !== object.h);
    const parent = this.objects.get(object.parent);
    if (parent) parent.children = parent.children.filter((h) => h !== object.h);
  }

  getParent(object: GraphicObject, type: string): GraphicObject | undefined {
    let parent: GraphicObject | undefined = object;
    while (parent && parent.type !== type) parent = this.objects.get(parent.parent);
    return parent;
  }

  /** From the back to the front, with the content of the groups. */
  *walk(parent: GraphicObject): Generator<GraphicObject> {
    for (let i = parent.children.length - 1; i >= 0; i--) {
      const child = this.objects.get(parent.children[i]!);
      if (!child?.isVisible) continue;
      if (child.type === 'hggroup' || child.type === 'hgtransform') yield* this.walk(child);
      else yield child;
    }
  }
}
