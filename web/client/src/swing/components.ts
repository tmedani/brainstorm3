// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useSyncExternalStore } from 'react';
import { toList } from '../api/decode';
import { getActionTime, PAGE } from '../api/page_time';
import type { UiChanges, UiDescription } from '../api/types';
import { sendInput } from '../state/input';

/** Control of Brainstorm: its children are only identifiers. */
export interface Component extends Omit<UiDescription, 'children' | 'menuBar'> {
  children: number[];
  menuBar?: number;
}

/** Copy of the panels and windows of Brainstorm. Each component of the page is updated only when its control changes. */
class Components {
  private readonly list = new Map<number, Component>();
  private readonly listeners = new Map<number, Set<() => void>>();
  private readonly parents = new Map<number, number>();
  /** New values of the user, with the time of their action: MATLAB can still send an older state */
  private readonly edits = new Map<number, Map<string, { value: unknown; time: number }>>();

  get(id: number): Component | undefined {
    return this.list.get(id);
  }

  clear(): void {
    this.list.clear();
    this.parents.clear();
    this.edits.clear();
    for (const id of this.listeners.keys()) this.notify(id);
  }

  apply(changes: UiChanges): void {
    for (const description of toList(changes.changed)) this.add(description, false, changes.time === undefined ? Infinity : getActionTime(changes.time));
  }

  /** time: last action of this page that MATLAB received before */
  private add(description: UiDescription, isChild: boolean, time: number): void {
    const old = this.list.get(description.id);
    const { children, menuBar, ...rest } = description;
    const component: Component = { ...rest, children: old?.children ?? [] };
    if (children !== undefined) {
      component.children = toList(children).map((c) => c.id);
      for (const id of component.children) this.parents.set(id, description.id);
    }
    // Only the parent knows the position
    if (!isChild && old?.position !== undefined) component.position = old.position;
    if (menuBar) component.menuBar = menuBar.id;
    const edits = this.edits.get(description.id);
    edits?.forEach((edit, name) => {
      if (edit.time > time) Object.assign(component, { [name]: edit.value });
      else edits.delete(name);
    });
    this.list.set(description.id, component);
    for (const child of toList(children)) this.add(child, true, time);
    if (menuBar) this.add(menuBar, true, time);
    this.notify(description.id);
    // The parent hides the place of the children that are not displayed
    const parent = this.parents.get(description.id);
    if (!isChild && parent !== undefined && old?.visible !== component.visible) this.update(parent, {});
  }

  /** The page shows the new value before the answer of MATLAB. MATLAB sends its own value if it is different. Next: sendEvent() */
  change(id: number, values: Partial<Component>): void {
    let edits = this.edits.get(id);
    if (!edits) this.edits.set(id, (edits = new Map()));
    for (const [name, value] of Object.entries(values)) edits.set(name, { value, time: Infinity });
    this.update(id, values);
  }

  /** The new values of this control are sent. */
  setTime(id: number, time: number): void {
    this.edits.get(id)?.forEach((edit) => (edit.time = Math.min(edit.time, time)));
  }

  /** MATLAB did not accept the action. */
  forget(id: number): void {
    this.edits.delete(id);
  }

  private update(id: number, values: Partial<Component>): void {
    const old = this.list.get(id);
    if (!old) return;
    this.list.set(id, { ...old, ...values });
    this.notify(id);
  }

  private notify(id: number): void {
    this.listeners.get(id)?.forEach((listener) => listener());
  }

  listen(id: number, listener: () => void): () => void {
    let set = this.listeners.get(id);
    if (!set) this.listeners.set(id, (set = new Set()));
    set.add(listener);
    return () => {
      set.delete(listener);
      if (set.size === 0 && this.listeners.get(id) === set) this.listeners.delete(id);
    };
  }
}

export const components = new Components();

export const useComponent = (id: number): Component | undefined => useSyncExternalStore((listener) => components.listen(id, listener), () => components.get(id));

/** Last action, in milliseconds. MATLAB sends it with the state of the panels */
let lastTime = 0;

/** Action of the user, see the function Event in bst_web_panel.m */
export function sendEvent(id: number, type: string, params: Record<string, unknown> = {}, key?: string): void {
  lastTime = Math.max(Date.now(), lastTime + 1);
  components.setTime(id, lastTime);
  sendInput({ command: 'panel.event', params: { id, type, ...params, time: lastTime, page: PAGE }, key: key && `${key}-${id}` });
}

/** Modifiers of Java */
export const getModifiers = (e: { shiftKey: boolean; ctrlKey: boolean; metaKey: boolean; altKey: boolean }): number =>
  (e.shiftKey ? 1 : 0) + (e.ctrlKey || e.metaKey ? 2 : 0) + (e.altKey ? 8 : 0);

const KEY_CODES: Record<string, number> = {
  Backspace: 8, Tab: 9, Enter: 10, Escape: 27, ' ': 32, PageUp: 33, PageDown: 34, End: 35, Home: 36, ArrowLeft: 37, ArrowUp: 38, ArrowRight: 39, ArrowDown: 40, Insert: 155, Delete: 127,
};

/** Keyboard event of Java. Null: this key has no code */
export function getKey(e: { key: string; shiftKey: boolean; ctrlKey: boolean; metaKey: boolean; altKey: boolean }): Record<string, unknown> | null {
  const { key } = e;
  const isFunction = /^F\d+$/.test(key);
  const keyCode = isFunction ? 111 + Number(key.slice(1)) : (KEY_CODES[key] ?? (key.length === 1 ? key.toUpperCase().charCodeAt(0) : 0));
  if (!keyCode) return null;
  const character = key.length === 1 ? key : String.fromCharCode(['Backspace', 'Tab', 'Enter', 'Escape', 'Delete'].includes(key) ? keyCode : 0);
  return { keyCode, character, modifiers: getModifiers(e) };
}
