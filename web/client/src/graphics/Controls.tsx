// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useEffect, useRef, useState, type CSSProperties } from 'react';
import { toList } from '../api/decode';
import { graphics, sendFigureEvent } from '../state/drawing';
import { isWaiting } from '../state/input';
import { ComponentView } from '../swing/ComponentView';
import { hasIcon, Icon } from '../text/Icon';
import { Text } from '../text/Label';
import { plainLines } from '../text/parse_label';
import { css } from './colors';
import { getBox, getFigureSize, getFontSize, type Box } from './layout';
import { drawSample, getLegend } from './legend';
import type { GraphicObject } from './objects';
import { isBlended } from './painter';

const place = ({ x, y, width, height }: Box): CSSProperties => ({ left: x, top: y, width, height });

/** Buttons, texts, panels and legends in front of the drawing. */
export function Controls({ figure }: { figure: GraphicObject }) {
  const list: GraphicObject[] = [];
  const add = (parent: GraphicObject) => {
    for (let i = parent.children.length - 1; i >= 0; i--) {
      const child = graphics.get(parent.children[i]!);
      if (!child?.isVisible) continue;
      if (child.type === 'uipanel') {
        add(child);
        if (child.str('title')) list.push(child);
      } else if (['uicontrol', 'hgjavacomponent', 'legend'].includes(child.type)) list.push(child);
    }
  };
  add(figure);
  const { height } = getFigureSize(figure);
  const texts = list.filter((c) => c.type === 'uicontrol' && c.str('style') === 'text').map((c) => ({ text: String(c.get('string') ?? '').trim(), box: getBox(graphics, c) }));
  return list.map((object) => {
    const box = getBox(graphics, object);
    if (object.type === 'uipanel') return <div key={object.h} className="figure-group" style={place(box)}><span>{object.str('title')}</span></div>;
    if (object.type === 'legend') return <Legend key={object.h} figure={figure} legend={object} />;
    // Not placed yet
    if (box.width < 2 || box.height < 2) return null;
    if (object.type === 'hgjavacomponent') return <div key={object.h} className="figure-panel" style={place(box)}><ComponentView id={object.panel} /></div>;
    return <Control key={object.h} figure={figure} control={object} box={box} figureHeight={height} name={getName(texts, box)} />;
  });
}

/** The text just before a field, on the same line: for the screen readers */
export function getName(texts: { text: string; box: Box }[], field: Box): string | undefined {
  const middle = field.y + field.height / 2;
  const before = texts.filter(({ text, box }) => text && box.y <= middle && box.y + box.height >= middle && box.x + box.width / 2 < field.x);
  return before.sort((a, b) => b.box.x - a.box.x)[0]?.text.replace(/\s*:$/, '');
}

interface ControlProps {
  figure: GraphicObject;
  control: GraphicObject;
  box: Box;
  figureHeight: number;
  name: string | undefined;
}

function Control({ figure, control, box, figureHeight, name }: ControlProps) {
  const value = control.get('string');
  const text = Array.isArray(value) ? value.join('\n') : String(value ?? '');
  const [draft, setDraft] = useState<string | null>(null);
  /** Text already sent. It stays in the field until MATLAB answers to the last one */
  const sent = useRef<string | null>(null);
  const key = `text-${control.h}`;
  useEffect(() => {
    if (sent.current === null || isWaiting(`${key}-${figure.h}`)) return;
    if (draft === sent.current) setDraft(null);
    sent.current = null;
  });
  const sendText = (next: string) => {
    sent.current = next;
    setDraft(next);
    sendFigureEvent(figure.h, 'control', { object: control.h, value: next }, key);
  };
  const send = (next?: unknown) => sendFigureEvent(figure.h, 'control', { object: control.h, ...(next === undefined ? {} : { value: next }) });
  const color = control.rgb('foregroundcolor') ?? [0, 0, 0];
  const background = control.rgb('backgroundcolor');
  const isBlack = Math.max(...color) < 0.02;
  const isLight = background !== null && (Math.min(...background) > 0.8 || isBlended(graphics, figure, control));
  const style: CSSProperties = {
    ...place(box), fontSize: Math.min(13, getFontSize(control, figureHeight) * 1.1), fontWeight: control.str('fontweight') === 'bold' ? 600 : undefined,
    // Black on light gray: colors of the page
    color: isBlack && isLight ? undefined : css(color), background: isLight || !background ? undefined : css(background), textAlign: control.str('horizontalalignment') as 'left',
  };
  const isDisabled = control.str('enable') !== 'on';
  const title = plainLines(control.str('tooltip') || control.str('tooltipstring')) || undefined;
  const icon = control.str('icon');
  const common = { style, title, disabled: isDisabled, 'data-control': control.h };
  const label = <Text text={text} />;
  const fieldName = title?.split('\n')[0] ?? name;
  switch (control.str('style')) {
    case 'text': return <span className="figure-control is-text" style={style} title={title}>{label}</span>;
    case 'edit': return (
      <input type="text" className="figure-control ui-text" {...common} aria-label={fieldName} value={draft ?? text} onChange={(e) => setDraft(e.target.value)}
        onBlur={() => {
          if (draft === null || draft === sent.current) return;
          if (draft !== text || sent.current !== null) sendText(draft);
          else setDraft(null);
        }}
        onKeyDown={(e) => e.key === 'Enter' && sendText(draft ?? text)} />
    );
    case 'checkbox': case 'radiobutton': return (
      <label className="figure-control ui-check" style={style} title={title}>
        <input type={control.str('style') === 'checkbox' ? 'checkbox' : 'radio'} checked={control.num('value') === control.num('max')} disabled={isDisabled}
          onChange={(e) => send(e.target.checked ? control.num('max') : control.num('min'))} />{label}
      </label>
    );
    case 'slider': return (
      <input type="range" className="figure-control ui-slider" {...common} aria-label={fieldName} value={control.num('value')} min={control.num('min')} max={control.num('max')} step="any" onChange={(e) => send(Number(e.target.value))} />
    );
    case 'popupmenu': return (
      <select className="figure-control ui-combo" {...common} aria-label={fieldName} value={control.num('value')} onChange={(e) => send(Number(e.target.value))}>
        {toList(value as string | string[]).map((item, i) => <option key={i} value={i + 1}>{item}</option>)}
      </select>
    );
    case 'togglebutton': case 'pushbutton': {
      const isToggle = control.str('style') === 'togglebutton';
      const isOn = control.num('value') === control.num('max');
      // Buttons of a dark figure: no frame
      return (
        <button type="button" className={`figure-control ui-button${isLight ? '' : ' is-flat'}`} {...common} aria-pressed={isToggle ? isOn : undefined} aria-label={title?.split('\n')[0]}
          onClick={() => send(isToggle ? (isOn ? control.num('min') : control.num('max')) : undefined)}>
          {icon && hasIcon(icon) ? <Icon name={icon} /> : label}
        </button>
      );
    }
    default: return null;
  }
}

// ===== TOOLBAR =====
/** Buttons above the drawing: manual registration of the sensors or of a surface, sphere of the head model. */
export function Toolbar({ figure }: { figure: GraphicObject }) {
  const getVisible = (parent: GraphicObject) => parent.children.map((h) => graphics.get(h)).filter((child) => child?.isVisible) as GraphicObject[];
  const bars = getVisible(figure).filter((child) => child.type === 'uitoolbar');
  // The last one created is the first of the list
  const tools = bars.reverse().flatMap((bar) => getVisible(bar).reverse());
  if (tools.length === 0) return null;
  return (
    <div className="figure-toolbar" role="toolbar" aria-label="Tools of this figure">
      {tools.map((tool, i) => {
        const title = plainLines(tool.str('tooltip') || tool.str('tooltipstring')) || undefined;
        // Without the explanations: "Rotation/X: Press right button and move mouse up/down"
        const name = title?.split(/\n|: Press /)[0];
        return (
          <button
            key={tool.h} type="button" className={i > 0 && tool.str('separator') === 'on' ? 'has-separator' : undefined} title={title} aria-label={name} data-control={tool.h}
            disabled={tool.str('enable') !== 'on'} aria-pressed={tool.type === 'uitoggletool' ? tool.str('state') === 'on' : undefined}
            onClick={() => sendFigureEvent(figure.h, 'control', { object: tool.h })}
          >
            {hasIcon(tool.str('icon')) ? <Icon name={tool.str('icon')} /> : name}
          </button>
        );
      })}
    </div>
  );
}

// ===== LEGEND =====
function Legend({ figure, legend }: { figure: GraphicObject; legend: GraphicObject }) {
  const place = getLegend(graphics, figure, legend);
  if (!place) return null;
  const { left, right, top, bottom, maxHeight, fontSize } = place;
  const style: CSSProperties = { left, right, top, bottom, maxHeight, fontSize, translate: place.isCentered ? '-50% 0' : undefined, flexDirection: place.isRow ? 'row' : 'column' };
  return (
    <div className={`figure-legend${legend.str('box') === 'off' ? ' is-flat' : ''}`} style={style}>
      {place.items.map(({ name, plot }, i) => (
        <button key={i} type="button" className={plot && !plot.isVisible ? 'is-off' : undefined} onClick={() => sendFigureEvent(figure.h, 'legend', { object: legend.h, item: i + 1 })}>
          <Sample plot={plot} />{name}
        </button>
      ))}
    </div>
  );
}

function Sample({ plot }: { plot: GraphicObject | undefined }) {
  if (!plot) return null;
  if (plot.type !== 'line') return <span className="legend-box" style={{ background: css(plot.rgb('facecolor') ?? [0.5, 0.5, 0.5]) }} />;
  const draw = (canvas: HTMLCanvasElement | null) => {
    const ctx = canvas?.getContext('2d');
    if (!ctx) return;
    ctx.setTransform(2, 0, 0, 2, 0, 0);
    ctx.clearRect(0, 0, 22, 12);
    drawSample(ctx, plot, 0, 6, 22);
  };
  return <canvas ref={draw} className="legend-line" width="44" height="24" aria-hidden="true" />;
}
