// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useEffect, useRef, useState } from 'react';
import { getGraphicsInfo, testGraphics } from '../graphics/scene3d';
import { getAdvice, useDisplay, type GraphicsTest } from '../state/display';
import { setState, useStore } from '../state/store';
import { setTheme, useTheme } from '../state/theme';
import { Dialog } from './Dialog';

const QUALITY_NAMES = [[0.5, 'Fast'], [1, 'Normal'], [2, 'Sharp']] as const;

/** Replaces the options "OpenGL rendering" and "Use smooth Matlab graphics" of the desktop version: here, the web browser draws. */
export function DisplayDialog() {
  const isDisplay = useStore((s) => s.isDisplay);
  return isDisplay ? <DisplayWindow /> : null;
}

/** Short version of the part 6 of web/GUIDE.md */
function DisplayHelp() {
  const ref = useRef<HTMLElement>(null);
  // The button is at the bottom of the window, this text at the top
  useEffect(() => void ref.current?.scrollIntoView({ block: 'nearest' }), []);
  return (
    <section ref={ref} id="display-help" className="display-help" aria-label="Help">
      <h3>What is this window for?</h3>
      <p>Brainstorm draws the brain, the head, the sensors and the sources in 3D. In the web version, your web browser draws them, with the graphics card of the computer in front of you. MATLAB only computes the values.</p>
      <p>These settings change the display only. <strong>They never change your data or your results.</strong></p>
      <h3>What can I do here?</h3>
      <dl>
        <dt>Everything works well</dt><dd>Nothing to change.</dd>
        <dt>The 3D figures turn slowly</dt><dd>Select "Fast".</dd>
        <dt>You want a finer picture on the screen</dt><dd>Select "Sharp" and "Smooth edges".</dd>
        <dt>A 3D figure is empty or strange</dt><dd>Click on "Test". You must see a ball, red at the top and blue at the bottom. The text under it says what to do.</dd>
        <dt>"Drawn by: the processor"</dt><dd>The figures are correct, but slower. Turn on the graphics acceleration in the settings of your web browser, then start it again.</dd>
      </dl>
    </section>
  );
}

function DisplayWindow() {
  const settings = useDisplay();
  const theme = useTheme((s) => s.theme);
  const canvas = useRef<HTMLCanvasElement>(null);
  const [test, setTest] = useState<GraphicsTest | null>(null);
  const [isTesting, setIsTesting] = useState(false);
  const [isHelp, setIsHelp] = useState(false);
  // Another graphics card after a change of the settings
  const [info, setInfo] = useState(getGraphicsInfo);
  useEffect(() => {
    setInfo(getGraphicsInfo());
    setTest(null);
  }, [settings.isLowPower, settings.isSmooth]);
  const isOpen = useRef(true);
  useEffect(() => {
    isOpen.current = true;
    return () => void (isOpen.current = false);
  }, []);
  const close = () => setState({ isDisplay: false });
  const runTest = async () => {
    setIsTesting(true);
    try {
      setTest(await testGraphics(canvas.current!, () => !isOpen.current));
    } finally {
      setIsTesting(false);
    }
  };
  return (
    <Dialog
      title="Display and 3D graphics" className="is-display" onClose={close}
      footer={
        <>
          <button type="button" className="button display-help-button" aria-expanded={isHelp} aria-controls={isHelp ? 'display-help' : undefined} title="What is this window for?" onClick={() => setIsHelp(!isHelp)}>{isHelp ? 'Hide help' : 'Help'}</button>
          <button type="button" className="button is-primary" onClick={close}>Close</button>
        </>
      }
    >
      {isHelp && <DisplayHelp />}
      <fieldset>
        <legend>Colors</legend>
        <label><input type="radio" name="theme" checked={theme === 'light'} onChange={() => setTheme('light')} />Light</label>
        <label><input type="radio" name="theme" checked={theme === 'dark'} onChange={() => setTheme('dark')} />Dark</label>
        <p>Size of the texts: use the zoom of the web browser (Ctrl and +, Ctrl and -).</p>
      </fieldset>
      <fieldset>
        <legend>3D figures</legend>
        {QUALITY_NAMES.map(([quality, name]) => (
          <label key={quality}><input type="radio" name="quality" checked={settings.quality === quality} onChange={() => useDisplay.setState({ quality })} />{name}</label>
        ))}
        <label className="is-line"><input type="checkbox" checked={settings.isSmooth} disabled={isTesting} onChange={(e) => useDisplay.setState({ isSmooth: e.target.checked })} />Smooth edges (antialiasing)</label>
        <label className="is-line"><input type="checkbox" checked={settings.isLowPower} disabled={isTesting} onChange={(e) => useDisplay.setState({ isLowPower: e.target.checked })} />Computer with two graphics cards: ask for the one that uses less energy</label>
        <p>"Fast" is for slow computers and remote desktops. The pictures that you save are always drawn with the normal quality or better.</p>
      </fieldset>
      <fieldset>
        <legend>Graphics card</legend>
        <div className="display-test">
          <canvas ref={canvas} width="480" height="360" aria-label="Test picture: a ball, red at the top and blue at the bottom" role="img" />
          <dl>
            <dt>Drawn by</dt><dd>{info ? (info.isSoftware ? 'the processor (slow)' : 'the graphics card') : 'nothing'}</dd>
            <dt>Name</dt><dd>{info?.name || '-'}</dd>
            <dt>Version</dt><dd>{info?.version || '-'}</dd>
            <dt>Test</dt><dd>{test ? `${test.isCorrect ? 'Correct picture' : 'Picture not correct'}, ${test.rate} images per second` : '-'}</dd>
          </dl>
        </div>
        <p role="status">{getAdvice(info, test)}</p>
        <button type="button" className="button" disabled={!info || isTesting} onClick={() => void runTest()}>{isTesting ? 'Testing...' : 'Test'}</button>
      </fieldset>
    </Dialog>
  );
}
