// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useMemo, useState } from 'react';
import { getTimeWindow } from '../figures/time';
import { setSignalOptions, setSurfaceOptions, setUniform } from '../state/figures';
import { setState, useStore, type SurfaceOptions, type ToolTab } from '../state/store';
import { setPage } from '../state/time';
import { Icon } from '../text/Icon';
import { Group, Slider } from './Group';

const TABS: { id: ToolTab; name: string }[] = [
  { id: 'record', name: 'Record' }, { id: 'filter', name: 'Filter' }, { id: 'surface', name: 'Surface' }, { id: 'scout', name: 'Scout' },
];

export function ToolTabs() {
  const tab = useStore((s) => s.tab);
  return (
    <section className="tools" aria-label="Tools">
      <div className="tabs" role="tablist">
        {TABS.map((t) => (
          <button key={t.id} type="button" role="tab" aria-selected={tab === t.id} onClick={() => setState({ tab: t.id })}>{t.name}</button>
        ))}
        <button type="button" className="tab-add" disabled title="Other panels: not available in the browser yet">+</button>
      </div>
      <div className="tab-content" role="tabpanel" aria-label={TABS.find((t) => t.id === tab)!.name}>
        {tab === 'record' && <RecordTab />}
        {tab === 'surface' && <SurfaceTab />}
        {tab === 'filter' && <p className="tab-note">The online filters are not available in the browser yet. To filter a file, drag it to the box “Files to process”, then RUN, and select “Band-pass filter”.</p>}
        {tab === 'scout' && <p className="tab-note">The scouts are not available in the browser yet.</p>}
      </div>
    </section>
  );
}

// ===== RECORD =====
function RecordTab() {
  const figures = useStore((s) => s.figures);
  const active = useStore((s) => s.active);
  const isUniform = useStore((s) => s.isUniform);
  const figure = figures.find((f) => f.id === active && f.kind === 'timeseries') ?? figures.find((f) => f.kind === 'timeseries');
  const options = useStore((s) => (figure ? s.signalOptions[figure.id] : undefined));
  const window = useMemo(() => getTimeWindow(figures), [figures]);
  const [start, setStart] = useState<string | null>(null);
  const isRaw = window?.isRaw ?? false;
  const validate = () => {
    if (start !== null && start.trim() !== '' && Number.isFinite(Number(start))) void setPage(Number(start));
    setStart(null);
  };
  return (
    <>
      <div className="tab-toolbar">
        <button type="button" className="tool-button is-toggle" disabled={!figure} aria-pressed={options?.isColumn ?? false} title="Display the channels in columns, or superimposed" aria-label="Column view"
          onClick={() => figure && setSignalOptions(figure.id, { isColumn: !options!.isColumn, gain: 1 })}><Icon name="iconTSDisplayMode" /></button>
        <button type="button" className="tool-button is-toggle" disabled={!figure} aria-pressed={isUniform} title="Uniform amplitude scale" aria-label="Uniform amplitude scale"
          onClick={() => setUniform(!isUniform)}><Icon name="iconTSSynchro" /></button>
        <button type="button" className="tool-menu" disabled title="Montages: not available in the browser yet">All</button>
      </div>
      <Group title="Page settings" isDisabled={!isRaw}>
        <div className="page-settings">
          <label>Epoch:<input type="text" value="1" disabled readOnly /></label>
          <label>Start:<input
            type="text" inputMode="decimal" value={start ?? (isRaw ? window!.start.toFixed(2) : '0')}
            onChange={(e) => setStart(e.target.value)} onBlur={validate} onKeyDown={(e) => e.key === 'Enter' && validate()}
          /></label>
          <label>Duration:<input type="text" value={isRaw ? (window!.stop - window!.start).toFixed(2) : '0'} disabled readOnly /></label>
          <span>s</span>
        </div>
      </Group>
      <Group title="Events" isDisabled className="is-filling">
        <p className="tab-note">The events are not displayed in the browser yet.</p>
      </Group>
    </>
  );
}

// ===== SURFACE =====
function SurfaceTab() {
  const figures = useStore((s) => s.figures);
  const active = useStore((s) => s.active);
  const figure = figures.find((f) => f.id === active && f.kind === 'surface') ?? figures.find((f) => f.kind === 'surface');
  const options = useStore((s) => (figure ? s.surfaceOptions[figure.id] : undefined));
  if (!figure || !options) return <p className="tab-note">Open a surface or a source map to change its display.</p>;
  const set = (o: Partial<SurfaceOptions>) => setSurfaceOptions(figure.id, o);
  const isMap = figure.dataMinMax?.length === 2;
  const toggle = (name: 'left' | 'right' | 'struct', text: string) => (
    <button type="button" className="button is-toggle" aria-pressed={options.hemisphere === name} onClick={() => set({ hemisphere: options.hemisphere === name ? 'none' : name })}>{text}</button>
  );
  const resect = (axis: 0 | 1 | 2) => (
    <input
      type="range" min={-100} max={100} value={Math.round(100 * options.resect[axis])} aria-label={`Resect ${'XYZ'[axis]}`} title={`Resect ${'XYZ'[axis]}`}
      onChange={(e) => set({ resect: options.resect.map((v, i) => (i === axis ? Number(e.target.value) / 100 : v)) as SurfaceOptions['resect'] })}
    />
  );
  return (
    <>
      <div className="tab-toolbar">
        <span className="tool-button is-toggle" aria-pressed="true" title={figure.surfaceType}><Icon name={figure.surfaceType === 'Scalp' ? 'iconScalp' : 'iconCortex'} /></span>
        <span className="tab-file" title={figure.surfaceFile}>{figure.surfaceType}</span>
        <span className="spacer" />
        <button type="button" className="tool-button" disabled title="Add a surface: not available in the browser yet"><Icon name="iconSurfaceAdd" /></button>
        <button type="button" className="tool-button" disabled title="Remove surface from figure: not available in the browser yet"><Icon name="iconSurfaceRemove" /></button>
      </div>
      <Group title="Surface options">
        <Slider label="Transp.:" title="Surface transparency" value={Math.round(100 * options.alpha)} onChange={(v) => set({ alpha: v / 100 })} />
        <SmoothSlider value={options.smooth} onChange={(smooth) => set({ smooth })} />
        <div className="button-row">
          <button type="button" className="button is-toggle" aria-pressed={options.isSulci} onClick={() => set({ isSulci: !options.isSulci })} title="Show/hide sulci map">Sulci</button>
          <button type="button" className="button is-toggle" aria-pressed={options.isEdges} onClick={() => set({ isEdges: !options.isEdges })} title="Show/hide surface triangles">Edge</button>
        </div>
      </Group>
      <Group title="Data options" isDisabled={!isMap}>
        <Slider label="Amplitude:" title="Hide the lowest values" isDisabled={!isMap} value={Math.round(100 * options.threshold)} onChange={(v) => set({ threshold: v / 100 })} />
        <Slider label="Min size:" title="Not available in the browser yet" isDisabled value={0} text="1" onChange={() => {}} />
        <Slider label="Transp:" title="Transparency of the map" isDisabled={!isMap} value={Math.round(100 * options.dataAlpha)} onChange={(v) => set({ dataAlpha: v / 100 })} />
      </Group>
      <Group title="Resect [X,Y,Z]">
        <div className="resect">{resect(0)}{resect(1)}{resect(2)}</div>
        <div className="button-row">
          {toggle('left', 'Left')}{toggle('right', 'Right')}{toggle('struct', 'Struct')}
          <button type="button" className="button" onClick={() => set({ hemisphere: 'none', resect: [0, 0, 0] })}>Reset</button>
        </div>
      </Group>
      <p className="surface-size">Vertices: {figure.nVertices}<span>Faces: {figure.nFaces}</span></p>
    </>
  );
}

/** The smoothed surface is computed by MATLAB: only when the slider is released. */
function SmoothSlider({ value, onChange }: { value: number; onChange: (value: number) => void }) {
  const [draft, setDraft] = useState<number | null>(null);
  const send = () => {
    if (draft !== null && draft !== value) onChange(draft);
    setDraft(null);
  };
  return (
    <div onPointerUp={send} onKeyUp={send} onBlur={send}>
      <Slider label="Smooth:" title="Smooth surface" value={Math.round(100 * (draft ?? value))} onChange={(v) => setDraft(v / 100)} />
    </div>
  );
}
