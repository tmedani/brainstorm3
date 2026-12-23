// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useCallback, useEffect, useMemo, useRef, useState, type KeyboardEvent, type PointerEvent as ReactPointerEvent } from 'react';
import { call } from '../api/connection';
import { toList } from '../api/decode';
import type { Colormap, Figure, MapScale, MenuItem, SurfaceAnswer } from '../api/types';
import { Menu, type Place } from '../menu/Menu';
import { getColormap, getSurface } from '../state/figures';
import { copyView, flagChannels, scenes, selectChannels, viewRelated } from '../state/links';
import { useStore } from '../state/store';
import { useTime } from '../state/time';
import { computeVertexColors, getColorLimits, getThresholdMarks, toGradient, type Limits } from './colors';
import { FigureError } from './FigureError';
import { MapLoader } from './map_loader';
import { SurfaceScene, type ViewName } from './SurfaceScene';
import { formatTick, formatTime, getSampleIndex, getTicks, getTimeStep, getTimeUnit, getTimeWindow } from './time';
import { formatUnits } from './units';

const VIEW_KEYS: Record<string, ViewName> = { 1: 'left', 2: 'bottom', 3: 'right', 4: 'front', 5: 'top', 6: 'back' };

const loadColormapMenu = async () => toList((await call<{ items: MenuItem[] }>('menu.main', { name: 'Colormaps' })).items);

export function SurfaceFigure({ figure }: { figure: Figure }) {
  const options = useStore((s) => s.surfaceOptions[figure.id]!);
  const dataRevision = useStore((s) => s.dataRevision);
  const colormapRevision = useStore((s) => s.colormapRevision);
  const box = useRef<HTMLDivElement>(null);
  const canvas = useRef<HTMLCanvasElement>(null);
  const label = useRef<HTMLDivElement>(null);
  const scene = useRef<SurfaceScene | null>(null);
  const loader = useRef<MapLoader | null>(null);
  const [surface, setSurface] = useState<SurfaceAnswer | null>(null);
  const [map, setMap] = useState<Colormap | null>(null);
  const [bar, setBar] = useState<{ limits: Limits; scale: MapScale } | null>(null);
  const [error, setError] = useState('');
  const [isSupported, setSupported] = useState(true);
  const [menu, setMenu] = useState<{ place: Place; items: MenuItem[] } | null>(null);
  const closeMenu = useCallback(() => setMenu(null), []);
  const isMap = figure.dataMinMax !== undefined && figure.dataMinMax !== null && figure.dataMinMax.length === 2;

  // ===== SCENE =====
  useEffect(() => {
    let view: SurfaceScene;
    try {
      view = new SurfaceScene(canvas.current!, figure.viewRotation, figure.surfaceType === 'Cortex' ? 0.87 : figure.surfaceType === 'Scalp' ? 1.1 : 1);
    } catch {
      setSupported(false);
      return;
    }
    scene.current = view;
    scenes.set(figure.id, view);
    const observer = new ResizeObserver(([entry]) => view.resize(entry!.contentRect.width, entry!.contentRect.height));
    observer.observe(box.current!);
    return () => {
      observer.disconnect();
      view.dispose();
      scene.current = null;
      if (scenes.get(figure.id) === view) scenes.delete(figure.id);
    };
    // The position of the camera is lost only when the figure shows another surface
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [figure.surfaceFile]);

  useEffect(() => {
    let isOpen = true;
    setSurface(null);
    getSurface(figure.surfaceFile, figure.context).then((answer) => {
      if (!isOpen || !scene.current) return;
      scene.current.setSurface(answer);
      setSurface(answer);
    }, (err: Error) => isOpen && setError(err.message));
    return () => {
      isOpen = false;
    };
  }, [figure.surfaceFile]);

  useEffect(() => {
    if (!surface || !scene.current) return;
    if (options.smooth === 0) {
      scene.current.setVertices(surface.vertices.values);
      return;
    }
    let isOpen = true;
    call<Pick<SurfaceAnswer, 'vertices'>>('surface.smooth', { file: figure.surfaceFile, smooth: options.smooth })
      .then((answer) => isOpen && scene.current?.setVertices(answer.vertices.values), (err: Error) => isOpen && setError(err.message));
    return () => {
      isOpen = false;
    };
  }, [surface, options.smooth, figure.surfaceFile]);

  useEffect(() => {
    if (surface) scene.current?.setOptions(options, figure.anatomyColor?.[0] ?? [0.45, 0.45, 0.45]);
  }, [surface, options, figure.anatomyColor]);

  // ===== MAP =====
  useEffect(() => {
    if (!isMap) return;
    let isOpen = true;
    getColormap(figure.colormapType!).then((answer) => isOpen && setMap(answer), (err: Error) => isOpen && setError(err.message));
    return () => {
      isOpen = false;
    };
  }, [isMap, figure.colormapType, colormapRevision]);

  const noSulci = useMemo(() => new Uint8Array(surface?.sulci.rows ?? 0), [surface]);
  const drawMap = useCallback(() => {
    const view = scene.current;
    if (!surface || !view || !figure.anatomyColor) return;
    const anatomy = { colors: figure.anatomyColor, sulci: options.isSulci ? surface.sulci.values : noSulci };
    if (!isMap) {
      computeVertexColors(view.colorValues, anatomy, null, null, [0, 0], 0, 0);
      view.updateColors();
      return;
    }
    const index = getSampleIndex(figure, useTime.getState().time);
    const sample = loader.current?.get(index);
    // Until the map is here, the previous one stays with its own time
    const scale = loader.current?.scale;
    if (!sample || !map || !scale) return;
    const range = getColorLimits(map, sample.forLimits, scale.dataMinMax);
    computeVertexColors(view.colorValues, anatomy, sample.values, map, range, options.threshold, options.dataAlpha);
    view.updateColors();
    setBar((old) => (old && old.scale === scale && old.limits[0] === range[0] && old.limits[1] === range[1] ? old : { limits: range, scale }));
    canvas.current!.dataset.sample = String(index);
    if (label.current) {
      const window = getTimeWindow([figure]);
      const unit = window && getTimeUnit(window);
      label.current.textContent = unit ? `${formatTime(figure.timeStart + index * getTimeStep(figure), unit)} ${unit.unit}` : '';
    }
  }, [surface, noSulci, figure, options.isSulci, options.threshold, options.dataAlpha, isMap, map]);

  const drawRef = useRef(drawMap);
  useEffect(() => {
    drawRef.current = drawMap;
    drawMap();
  }, [drawMap]);

  useEffect(() => {
    if (!isMap) return;
    setError('');
    const maps = new MapLoader(figure.id, figure.nVertices!, figure.nTime, () => drawRef.current(), (err) => setError(err.message));
    loader.current = maps;
    drawRef.current();
    return () => maps.close();
  }, [isMap, figure.id, figure.file, figure.nVertices, figure.nTime, figure.timeStart, dataRevision]);

  useEffect(() => useTime.subscribe((s, old) => {
    if (s.time !== old.time) drawRef.current();
  }), []);

  // ===== MOUSE =====
  const onPointerDown = (e: ReactPointerEvent<HTMLCanvasElement>) => {
    const element = e.currentTarget;
    const start = { x: e.clientX, y: e.clientY };
    let { x, y } = start;
    let isMoved = false;
    // Right button on the desktop: menu. Middle button or Ctrl: move.
    const isMove = e.button === 1 || e.ctrlKey || e.metaKey;
    const isRight = e.button === 2;
    element.setPointerCapture(e.pointerId);
    const move = (ev: PointerEvent) => {
      if (Math.hypot(ev.clientX - start.x, ev.clientY - start.y) > 3) isMoved = true;
      if (!isMoved || isRight) return;
      if (isMove) scene.current?.move(ev.clientX - x, ev.clientY - y);
      else if (ev.shiftKey) scene.current?.roll(ev.clientX - x);
      else scene.current?.rotate((ev.clientX - x) / 2, (ev.clientY - y) / 2);
      x = ev.clientX;
      y = ev.clientY;
    };
    const up = () => {
      element.removeEventListener('pointermove', move);
      if (isRight) openMenu(x, y);
    };
    element.addEventListener('pointermove', move);
    element.addEventListener('lostpointercapture', up, { once: true });
  };

  useEffect(() => {
    // React listens to the wheel without the possibility to stop the page
    const element = canvas.current!;
    const wheel = (e: WheelEvent) => {
      e.preventDefault();
      const n = Math.min(3, Math.abs(e.deltaMode === 0 ? e.deltaY / 50 : e.deltaY));
      scene.current?.zoomBy(e.deltaY < 0 ? 1 + n / 20 : 1 / (1 + n / 20));
    };
    element.addEventListener('wheel', wheel, { passive: false });
    return () => element.removeEventListener('wheel', wheel);
  }, []);

  const openMenu = (x: number, y: number) => {
    const views: MenuItem[] = (Object.entries(VIEW_KEYS) as [string, ViewName][]).map(([key, name]) => ({
      kind: 'item', text: name[0]!.toUpperCase() + name.slice(1), shortcut: key, run: () => scene.current?.setView(name),
    }));
    setMenu({
      place: { x, y },
      items: [
        ...(figure.dataFile ? [
          { kind: 'item', text: 'View recordings', icon: 'iconTSDisplay', shortcut: 'Ctrl+R', run: () => void viewRelated(figure.id, 'recordings') },
          { kind: 'separator' },
        ] as MenuItem[] : []),
        ...(isMap ? [{ kind: 'menu', text: 'Colormaps', icon: 'iconColormapSources', load: loadColormapMenu } as MenuItem] : []),
        { kind: 'menu', text: 'Set view', icon: 'iconRotate', items: views },
        { kind: 'item', text: 'Reset view', icon: 'iconReset', shortcut: 'Double-click', run: () => scene.current?.reset() },
        { kind: 'item', text: 'Apply this view to all figures', icon: 'iconTSSynchro', shortcut: '=', run: () => copyView(figure.id, true) },
        { kind: 'item', text: 'Apply surface properties to all figures', shortcut: '*', run: () => copyView(figure.id, false) },
      ],
    });
  };
  // Same shortcuts as FigureKeyPressedCallback in figure_3d.m
  const onKeyDown = (e: KeyboardEvent) => {
    if (e.altKey || (e.target as Element).closest('.menu')) return;
    if (e.ctrlKey || e.metaKey) {
      const key = e.key.toLowerCase();
      if ((key !== 'r' && key !== 's') || !figure.dataFile) return;
      void viewRelated(figure.id, key === 'r' ? 'recordings' : 'results');
    } else if (e.key === '=' || e.key === '*') copyView(figure.id, e.key === '=');
    else if (VIEW_KEYS[e.key]) scene.current?.setView(VIEW_KEYS[e.key]!);
    else if (e.key === '+') scene.current?.zoomBy(1.1);
    else if (e.key === '-') scene.current?.zoomBy(1 / 1.1);
    else if (e.key === 'Escape' && e.shiftKey) {
      if (figure.dataFile) void flagChannels(figure.id, [], 'good');
    } else if (e.key === 'Escape') selectChannels([]);
    else return;
    e.preventDefault();
    e.stopPropagation();
  };

  return (
    <div className="surface-figure" ref={box} tabIndex={-1} onKeyDown={onKeyDown}>
      <canvas ref={canvas} aria-label={`3D view: ${figure.title}`} onPointerDown={onPointerDown} onDoubleClick={() => scene.current?.reset()} onContextMenu={(e) => e.preventDefault()} />
      {isMap && !figure.isStatic && <div className="figure-time" ref={label} />}
      {isMap && map && bar && map.displayColorbar && <Colorbar map={map} limits={bar.limits} threshold={options.threshold} scale={bar.scale} />}
      {!surface && !error && isSupported && <div className="figure-wait"><span className="spinner" />Loading the surface…</div>}
      {!isSupported && <FigureError message="This web browser cannot display 3D figures. On a remote desktop (VNC), Chrome often refuses them: open this page in Firefox, or in the web browser of your own computer. Otherwise, check that the hardware acceleration is enabled in the settings of the web browser." />}
      {error && isSupported && <FigureError message={error} />}
      {menu && <Menu items={menu.items} place={menu.place} onClose={closeMenu} />}
    </div>
  );
}

function Colorbar({ map, limits, threshold, scale }: { map: Colormap; limits: Limits; threshold: number; scale: MapScale }) {
  const min = limits[0] * scale.factor;
  const max = limits[1] * scale.factor;
  const units = formatUnits(scale.units);
  const ticks = getTicks(min, max, 6);
  const marks = getThresholdMarks([min, max], threshold, map.isAbsoluteValues);
  return (
    <div className="colorbar" aria-label={`Colormap from ${min.toPrecision(3)} to ${max.toPrecision(3)} ${units}`}>
      <div className="colorbar-units">{units}</div>
      <div className="colorbar-scale">
        <div className="colorbar-colors" style={{ background: toGradient(map, 'to top') }} />
        {marks.map((v) => <span key={v} className="colorbar-mark" style={{ bottom: `${(100 * (v - min)) / (max - min)}%` }} />)}
        {ticks.map((t) => <span key={t} className="colorbar-tick" style={{ bottom: `${(100 * (t - min)) / (max - min)}%` }}>{formatTick(t, ticks)}</span>)}
      </div>
    </div>
  );
}
