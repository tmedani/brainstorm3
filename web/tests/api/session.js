// Starts the real MATLAB for the tests, without the page
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { Matlab } from '../../gateway/src/matlab.js';

const brainstormDir = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..', '..', '..');
const ARRAYS = {
  single: Float32Array, double: Float64Array, uint8: Uint8Array, uint16: Uint16Array, uint32: Uint32Array, int8: Int8Array, int16: Int16Array, int32: Int32Array,
};
/** In MATLAB, a list with only one element is written as the element. */
export const toList = (x) => (x === undefined || x === null ? [] : Array.isArray(x) ? x : [x]);

/** Replaces the description of the binary arrays by their values. */
function readArrays(value, binary) {
  if (Array.isArray(value)) return value.map((v) => readArrays(v, binary));
  if (value === null || typeof value !== 'object') return value;
  if (value.binary) {
    const { type, size, offset } = value.binary;
    const Type = ARRAYS[type];
    const bytes = binary.buffer.slice(binary.byteOffset + offset, binary.byteOffset + offset + size.reduce((a, b) => a * b, 1) * Type.BYTES_PER_ELEMENT);
    return { size, values: new Type(bytes) };
  }
  return Object.fromEntries(Object.entries(value).map(([name, v]) => [name, readArrays(v, binary)]));
}

/** Copy of the figures and of the panels, as in the page: see objects.ts and components.ts. */
class Drawing {
  objects = new Map();
  controls = new Map();
  roots = {};
  windows = [];
  number = -1;

  apply(message) {
    if (message.number <= this.number) return;
    this.number = message.number;
    const remove = (h) => {
      for (const child of this.getChildren(h)) remove(child.h);
      this.objects.delete(h);
    };
    toList(message.deleted).forEach(remove);
    for (const { h, type, parent, set, panel } of toList(message.objects)) {
      const object = this.objects.get(h) ?? { h, type, props: {}, panel: 0 };
      this.objects.set(h, object);
      object.parent = parent;
      Object.assign(object.props, set);
      if (panel !== undefined) object.panel = panel;
    }
    for (const info of toList(message.axes)) if (this.objects.has(info.h)) this.objects.get(info.h).axes = info;
    if (message.current !== undefined) this.current = message.current;
    if (!message.ui || Array.isArray(message.ui)) return;
    toList(message.ui.changed).forEach((c) => this.addControl(c));
    if (message.ui.roots) {
      this.roots = message.ui.roots;
      this.windows = toList(message.ui.windows);
    }
  }

  addControl({ children, menuBar, ...control }) {
    const old = this.controls.get(control.id);
    this.controls.set(control.id, { ...control, children: children === undefined ? (old?.children ?? []) : toList(children).map((c) => c.id) });
    toList(children).forEach((c) => this.addControl(c));
    if (menuBar) this.addControl(menuBar);
  }

  getChildren(h) {
    return [...this.objects.values()].filter((o) => o.parent === h && o.h !== 0);
  }
  /** All the objects of this type in a figure or in axes. */
  getObjects(h, type) {
    return this.getChildren(h).flatMap((o) => [...(o.type === type ? [o] : []), ...this.getObjects(o.h, type)]);
  }
  get figures() {
    return [...this.objects.values()].filter((o) => o.type === 'figure' && o.props.visible !== 'off');
  }

  /** All the controls that are visible in a panel or in a window. */
  getControls(id) {
    const control = this.controls.get(id);
    if (!control || control.visible === false) return [];
    return [control, ...control.children.flatMap((child) => this.getControls(child))];
  }
}

/**
 * Environment variables: BST_TEST_MATLAB (program), BST_TEST_HOME (folder made by create_test_database.m)
 * answers: for the questions during the start. options: other options of the class Matlab
 */
export async function openSession({ answers = [], ...options } = {}) {
  const matlab = new Matlab({
    brainstormDir,
    matlab: process.env.BST_TEST_MATLAB ?? 'matlab',
    home: process.env.BST_TEST_HOME,
    isLocal: true,
    ...options,
  });
  const events = [];
  const drawing = new Drawing();
  let context;
  let isOldTree = true;
  const send = async (command, params, n) => {
    const { result, binary } = await matlab.call(command, params, n);
    return readArrays(result, binary);
  };
  const session = {
    matlab,
    events,
    drawing,
    /** Answers to the next questions, in order. */
    answers: [...answers],
    /** The questions are not answered. */
    isSilent: false,
    /** protocolContext: number of the protocol, see bst_web_tree.m. By default: the current one, as in the page. */
    async call(command, params, protocolContext) {
      if (isOldTree && protocolContext === undefined && command !== 'tree.get') {
        isOldTree = false;
        ({ context } = await send('tree.get'));
      }
      const result = await send(command, params, protocolContext ?? context);
      if (command === 'tree.get') ({ context } = result);
      return result;
    },
    /** Events received since the last call of this function. */
    take(name) {
      const list = events.splice(0);
      return name ? list.filter((e) => e.event === name) : list;
    },
    /** Double-click on a node. Returns the new figures. */
    async open(id) {
      const old = new Set(drawing.objects.keys());
      await session.call('tree.open', { id });
      await session.waitEvents();
      return drawing.figures.filter((f) => !old.has(f.h));
    },
    /** Some of the figures do not belong to a file: memory.unload does not close them. */
    async closeAll() {
      await session.call('memory.unload');
      await session.waitEvents();
      for (const figure of drawing.figures) await session.act(figure, 'close');
      if (drawing.figures.length > 0) throw new Error(`Not closed: ${drawing.figures.map((f) => f.props.name)}`);
    },
    /** Mouse or keyboard in a figure. */
    async act(figure, type, params = {}) {
      const { h } = figure;
      const axes = drawing.getObjects(h, 'axes').find((a) => a.props.tag !== 'Colorbar')?.h ?? 0;
      await session.call('draw.event', { id: h, type, x: 100, y: 100, button: 1, clicks: 1, modifiers: [], axes, object: h, count: 1, key: '', character: '', ...params });
      await session.waitEvents();
    },
    press: (figure, key, modifiers = [], character = '') => session.act(figure, 'key', { key, character, modifiers }),
    /**
     * Control of a panel ("time", "tools", "process"), or of the window in front.
     * isRight: test, or text or tooltip of the control
     */
    getControl(panel, isRight) {
      const id = panel === 'window' ? drawing.windows.at(-1) : drawing.roots[panel];
      const isSame = (c) => (isRight instanceof RegExp ? isRight.test(c.text ?? '') || isRight.test(c.tooltip ?? '') : c.text === isRight || c.tooltip === isRight);
      return drawing.getControls(id).find(typeof isRight === 'function' ? isRight : isSame);
    },
    async use(panel, isRight, type = 'click', params = {}) {
      const control = session.getControl(panel, isRight);
      if (!control) throw new Error(`No control ${isRight} in the panel ${panel}`);
      await session.call('panel.event', { id: control.id, type, modifiers: 0, ...params });
      await session.waitEvents();
    },
    /** All the items of a menu, with its submenus. */
    async getItems(items) {
      const list = [];
      for (const item of toList(items)) {
        list.push(item);
        if (item.kind === 'menu') list.push(...(await session.getItems(item.items ?? (await session.call('menu.open', { id: item.id })).items)));
      }
      return list;
    },
    /** Item of the menu of some nodes, or of the menu bar. Returns the events. */
    async runItem(source, name, answers = []) {
      const { items } = Array.isArray(source) ? await session.call('menu.tree', { ids: source }) : await session.call('menu.main', { name: source });
      const item = (await session.getItems(items)).find((i) => i.text === name);
      if (!item) throw new Error(`No item ${name}`);
      session.take();
      session.answers.push(...answers);
      await session.call('menu.run', { id: item.id });
      await session.waitEvents();
      if (session.answers.length > 0) throw new Error(`${session.answers.length} questions were not asked`);
      return session.take();
    },
    /** Selects these files in the tab Process1, opens the pipeline editor, and adds a process of its menu. */
    async openPipeline(ids, ...names) {
      const isList = (c) => c.kind === 'BstTree';
      session.take();
      await session.use('process', isList, 'mouse', { button: 3, clicks: 1, x: 5, y: 5 });
      const clear = toList(session.take('popup').at(-1).items).find((i) => i.text === 'Clear list');
      await session.call('menu.run', { id: clear.id });
      if (ids.length > 0) await session.use('process', isList, 'drop', { ids });
      await session.use('process', 'Start');
      await session.use('window', (c) => c.kind === 'JButton' && /Add process/i.test(c.tooltip ?? ''));
      const popup = session.take('popup').at(-1);
      const item = names.reduce((items, text) => {
        const next = items.find((i) => i.text === text);
        if (!next) throw new Error(`No process ${text}: ${items.map((i) => i.text)}`);
        return next.items ? toList(next.items) : next;
      }, toList(popup.items));
      await session.call('menu.run', { id: item.id });
      await session.waitEvents();
    },
    /** Text of the report, when this window is open. */
    getReport: () => session.getControl('window', (c) => c.kind === 'JEditorPane')?.text ?? '',
    /** The figures are sent after the answer of a command, but before the answer of the next one. */
    async waitEvents() {
      if (matlab.state !== 'stopped') await send('session.info').catch(() => {});
      await new Promise((resolve) => setTimeout(resolve, 50));
    },
    /** All the nodes of the database explorer, with the content of all the folders. */
    async readTree() {
      let tree = await session.call('tree.get');
      for (let i = 0; i < 3 && toList(tree.lazy).length > 0; i++) {
        for (const k of toList(tree.lazy)) await session.call('tree.expand', { id: toList(tree.ids)[k] });
        tree = await session.call('tree.get');
      }
      for (const name of ['ids', 'types', 'names', 'files', 'protocols', 'iProtocols', 'bad']) tree[name] = toList(tree[name]);
      return tree;
    },
    quit: () => matlab.quit(),
  };
  matlab.on('event', (event, binary) => {
    if (event.event === 'draw') {
      drawing.apply(readArrays(event, binary));
      return;
    }
    events.push(event);
    if (event.event === 'tree') isOldTree = true;
    if (event.event === 'question' && !session.isSilent) {
      const answer = session.answers.shift() ?? null;
      setTimeout(() => matlab.answer(event.id, typeof answer === 'function' ? answer(event) : answer), 0);
    }
  });
  const tStart = Date.now();
  await matlab.start();
  await new Promise((resolve, reject) => {
    const check = () => {
      if (matlab.state === 'failed') reject(new Error(`${matlab.reason}\n${matlab.log}`));
      else if (matlab.state === 'ready') resolve();
      else setTimeout(check, 50);
    };
    check();
  });
  drawing.apply(await send('draw.get'));
  session.startTime = (Date.now() - tStart) / 1000;
  return session;
}
