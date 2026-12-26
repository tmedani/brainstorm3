// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

/**
 * Every Java function that Brainstorm calls must exist in the virtual classes of web/nojava.
 * Without it, the button that calls it displays "This window is not available in the browser yet".
 * When this test fails after an update of Brainstorm: add the function to the class.
 */
import assert from 'node:assert/strict';
import { readdirSync, readFileSync } from 'node:fs';
import { test } from 'node:test';
import { fileURLToPath } from 'node:url';

const ROOT = fileURLToPath(new URL('../../../', import.meta.url));
const files = (dir) => readdirSync(ROOT + dir, { recursive: true }).filter((f) => f.endsWith('.m')).map((f) => `${dir}/${f.replaceAll('\\', '/')}`);
const read = (file) => readFileSync(ROOT + file, 'latin1').replaceAll('\r', '');

// Functions that are never called in the browser. The files have another version there, or the function is only for the desktop
const NOT_USED = {
  getDefaultConfiguration: 'gui_layout.m: web/graphics/gui_layout.m. bst_splash.m: no start picture',
  getBufferedImage: 'bst_javacomponent.m: web/graphics', getRaster: 'bst_javacomponent.m', getDataBuffer: 'bst_javacomponent.m', getData: 'bst_javacomponent.m',
  setInvoker: 'gui_popup.m: web/graphics/gui_popup.m',
  setFileHidingEnabled: 'java_getfile.m: list of files of the page',
  toCharArray: 'bst_progress.m: progress bar of the page',
  getPathForLocation: 'panel_protocols.m: mouse of the explorer, done by the page',
  getChildIndices: 'panel_protocols.m: drag and drop', getSrcNodes: 'panel_protocols.m', getDestNode: 'panel_protocols.m',
  getContainer: 'panel_nodelist.m: table, not used by Brainstorm',
  getDirection: 'panel_record.m: arrows of the Java spinner',
  getHostName: 'bst_startup.m: name of the computer, with a test of Java', getHostAddress: 'bst_startup.m',
  getClass: '@BstPanel/display.m: only typed by a developer',
  getNodeValue: 'in_xml.m: web/nojava/in_xml.m', getNodeType: 'in_xml.m', getNodeName: 'in_xml.m',
};

test('all the Java functions used by Brainstorm exist in web/nojava', () => {
  const defined = new Set();
  for (const file of [...files('web/nojava'), ...files('web/graphics')]) {
    const text = read(file);
    if (!/^classdef/m.test(text)) continue;
    for (const m of text.matchAll(/^\s*function\s+(?:\[?[\w, ]+\]?\s*=\s*)?([\w.]+)/gm)) defined.add(m[1].split('.').pop());
    for (const block of text.matchAll(/^properties[\s\S]*?^end/gm)) for (const m of block[0].matchAll(/^\s+(\w+)\s*(?:=|;|$)/gm)) defined.add(m[1]);
  }
  assert.ok(defined.size > 300, `${defined.size} functions`);
  const missing = new Map();
  let nCalls = 0;
  for (const file of files('toolbox').filter((f) => !/^toolbox\/(web|realtime)\//.test(f))) {
    read(file).split('\n').forEach((line, i) => {
      if (/^\s*%/.test(line)) return;
      // jButton.setText(   ctrl.jList.getModel()   jContainer.handle{1}.isModal()   getEditor().getFormat()   ev.getSource()
      for (const m of line.matchAll(/(?:\bj[A-Z]\w*(?:\([^()]*\)|\{[^{}]*\})?|\bev|\bhandle\{1\}|\w\(\))\.([a-z]+[A-Z]\w*)(?=\s*\()/g)) {
        nCalls++;
        if (!defined.has(m[1]) && !(m[1] in NOT_USED)) missing.set(m[1], [...(missing.get(m[1]) ?? []), `${file}:${i + 1}`]);
      }
    });
  }
  assert.ok(nCalls > 3000, `${nCalls} calls`);
  assert.deepEqual([...missing].map(([name, places]) => `${name}: ${places.slice(0, 3).join(', ')}`), []);
});

test('all the Java constants used by Brainstorm exist in web/nojava', () => {
  const classes = new Map();
  for (const file of files('web/nojava')) if (/\/\+/.test(file)) classes.set(file.split('/').pop().slice(0, -2), read(file));
  const NOT_JAVA = ['BstFileSelector', 'XPathConstants', 'CoordinatesSelector'];
  const missing = new Set();
  let n = 0;
  for (const file of files('toolbox').filter((f) => !/^toolbox\/(web|realtime|script)\//.test(f))) {
    const text = read(file);
    if (!/\b(?:java|javax|org\.brainstorm)\./.test(text)) continue;
    text.split('\n').forEach((line, i) => {
      // JLabel.LEFT   javax.swing.JToolBar.VERTICAL   Not the fields of the files: ChannelMat.SCS, ProtocolInfo.STUDIES
      for (const [, name, constant] of line.replace(/%.*/, '').matchAll(/(?<![\w'])(?:javax?\.(?:\w+\.)+)?((?:[A-Z]\w*(?:Constants|Layout|Border|Model)|J[A-Z]\w+))\.([A-Z][A-Z_0-9]{2,})\b/g)) {
        n++;
        if (!NOT_JAVA.includes(name) && !classes.has(name)) missing.add(`${name}.${constant}: ${file}:${i + 1}`);
      }
    });
  }
  assert.ok(n > 100, `${n} constants`);
  assert.deepEqual([...missing], []);
});
