// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { createContext, useContext, useEffect, useRef, useState, type CSSProperties, type KeyboardEvent, type MouseEvent, type ReactNode } from 'react';
import { call } from '../api/connection';
import { toList } from '../api/decode';
import type { MenuItem } from '../api/types';
import { Menu } from '../menu/Menu';
import type { Place } from '../menu/place';
import { hasIcon, Icon } from '../text/Icon';
import { Text } from '../text/Label';
import { plainLines, plainText } from '../text/parse_label';
import { css, getLight, textColor } from '../text/text_color';
import { showToast } from '../state/messages';
import { components, getKey, getModifiers, sendEvent, useComponent, type Component } from './components';
import { getDefaultName, getFieldNames, type FieldNames } from './field_names';
import { FileList } from './FileList';
import { ListBox } from './ListBox';
import { renderChildren } from './layout';
import { Table } from './Table';

interface ViewProps {
  id: number;
  c: Component;
}

/** The panels with a black background (MRI viewer) use the colors of Brainstorm, and not the ones of the page. */
const DarkContext = createContext(false);

const isGray = (rgb: number[]) => Math.max(...rgb) - Math.min(...rgb) < 12;

/** One control of Brainstorm, with its content. */
export function ComponentView({ id }: { id: number }) {
  const c = useComponent(id);
  const isDark = useContext(DarkContext);
  if (!c || c.visible === false) return null;
  const isDarkPanel = c.background !== undefined && getLight(c.background) < 60 && c.children.length > 0;
  const view = <View id={id} c={c} />;
  return isDarkPanel !== isDark && isDarkPanel ? <DarkContext value>{view}</DarkContext> : view;
}

function View(props: ViewProps) {
  switch (props.c.kind) {
    case 'JLabel': return <LabelView {...props} />;
    case 'JButton': case 'JToggleButton': return <ButtonView {...props} />;
    case 'JCheckBox': case 'JRadioButton': return <CheckView {...props} />;
    case 'JTextField': return <TextView {...props} />;
    case 'JTextArea': return <TextView {...props} isArea />;
    case 'JEditorPane': return <EditorView {...props} />;
    case 'JSpinner': return <SpinnerView {...props} />;
    case 'JSlider': return <SliderView {...props} />;
    case 'JComboBox': return <ComboView {...props} />;
    case 'JList': return <ListView {...props} />;
    case 'BstTree': return <FileList {...props} />;
    case 'JTable': return <Table {...props} />;
    case 'JProgressBar': return <progress className="ui-progress" max={(props.c.max ?? 100) - (props.c.min ?? 0)} value={props.c.isIndeterminate ? undefined : (props.c.value ?? 0) - (props.c.min ?? 0)} />;
    case 'JSeparator': return <div className="ui-separator" role="separator" />;
    case 'Box': return <span className={props.c.isGlue ? 'ui-glue' : 'ui-strut'} style={getSize(props.c, true)} />;
    case 'JMenu': return <MenuView {...props} />;
    case 'JTabbedPane': return <TabsView {...props} />;
    case 'JSplitPane': return <SplitView {...props} />;
    default: return <PanelView {...props} />;
  }
}

function ListView({ id, c }: ViewProps) {
  return <ListBox id={id} c={c} name={useFieldProps(id, c)['aria-label']} />;
}

const render = (id: number): ReactNode => <ComponentView key={id} id={id} />;

// ===== STYLE =====
/** Preferred size: the texts of the page can need more space than the ones of Java. */
function getSize({ size }: Component, isExact = false): CSSProperties {
  if (!size) return {};
  const [width, height] = size;
  return isExact ? { width, height } : { minWidth: width > 0 ? `min(${width}px, 100%)` : undefined, minHeight: height > 0 ? height : undefined };
}

function useColors(c: Component): CSSProperties {
  const isDark = useContext(DarkContext);
  const isOwnDark = c.background !== undefined && getLight(c.background) < 60;
  const style: CSSProperties = {};
  if (c.color && (isDark || isOwnDark || !isGray(c.color))) style.color = isDark || isOwnDark || c.background ? css(c.color) : textColor(c.color);
  // The light gray backgrounds are the ones of the page
  if (c.background && (isDark || isOwnDark || !isGray(c.background))) style.background = css(c.background);
  return style;
}

const getTitle = (c: Component) => (c.tooltip ? plainLines(c.tooltip) || undefined : undefined);
const NamesContext = createContext<FieldNames>({ fields: {}, labels: {} });
/** Title of the frame or of the tab around the controls: for the fields without any label */
const GroupContext = createContext('');

/** Attributes of a field: name, unit */
function useFieldProps(id: number, c: Component) {
  const { name, unit } = useContext(NamesContext).fields[id] ?? {};
  const group = useContext(GroupContext);
  return { id: `field-${id}`, 'aria-label': name ?? getTitle(c)?.split('\n')[0] ?? (getDefaultName(group, c.kind) || undefined), 'aria-describedby': unit === undefined ? undefined : `label-${unit}` };
}

const getAlign = (align: number | undefined) => (align === 0 ? 'center' : align === 4 || align === 11 ? 'right' : 'left');
const has = (c: Component, name: string) => toList(c.on).includes(name);

const sendMouse = (id: number, e: MouseEvent, params: Record<string, unknown> = {}) => sendEvent(id, 'mouse', {
  button: e.button + 1, clicks: Math.max(1, e.detail), x: e.nativeEvent.offsetX, y: e.nativeEvent.offsetY, modifiers: getModifiers(e), ...params,
});

// ===== TEXTS AND BUTTONS =====
function LabelView({ id, c }: ViewProps) {
  const colors = useColors(c);
  const isActive = ['MouseClicked', 'MousePressed', 'MouseReleased'].some((name) => has(c, name));
  const field = useContext(NamesContext).labels[id];
  const Tag = field === undefined || isActive ? 'span' : 'label';
  return (
    <Tag
      id={`label-${id}`} htmlFor={Tag === 'label' ? `field-${field}` : undefined}
      className={`ui-label${isActive ? ' is-active' : ''}${c.enabled === false ? ' is-disabled' : ''}`} title={getTitle(c)} data-ui={id}
      style={{ ...getSize(c), ...colors, textAlign: getAlign(c.align), fontWeight: c.bold ? 600 : undefined }}
      role={isActive ? 'button' : undefined} tabIndex={isActive && c.enabled !== false ? 0 : undefined}
      onClick={isActive ? (e) => sendMouse(id, e) : undefined}
      onKeyDown={isActive ? (e) => {
        if (e.key !== 'Enter' && e.key !== ' ') return;
        e.preventDefault();
        e.stopPropagation();
        sendEvent(id, 'mouse', { button: 1, clicks: 1, x: 0, y: 0, modifiers: getModifiers(e) });
      } : undefined}
      onContextMenu={isActive ? (e) => {
        e.preventDefault();
        sendMouse(id, e, { button: 3 });
      } : undefined}
    >
      {c.icon && hasIcon(c.icon) && <Icon name={c.icon} />}
      <Text text={c.text ?? ''} />
    </Tag>
  );
}

function ButtonView({ id, c }: ViewProps) {
  const colors = useColors(c);
  const isToggle = c.kind === 'JToggleButton';
  const isOnBlack = useContext(DarkContext);
  const hasImage = c.icon !== undefined && hasIcon(c.icon);
  const isIcon = hasImage && !c.text;
  const isMenu = c.icon === 'iconMenu';
  return (
    <button
      type="button" className={isIcon ? `tool-button ui-icon-button${isOnBlack ? ' is-on-black' : ''}` : `button ui-button${isMenu ? ' is-menu' : ''}${/^[<>]+$/.test(c.text ?? '') ? ' is-arrow' : ''}`} data-ui={id} disabled={c.enabled === false} title={getTitle(c)}
      aria-pressed={isToggle ? (c.selected ?? false) : undefined} aria-label={isIcon ? getTitle(c)?.split('\n')[0] : undefined}
      style={{ ...(isIcon ? {} : getSize(c)), ...colors, fontWeight: c.bold ? 600 : undefined }}
      onClick={() => {
        if (isToggle) components.change(id, { selected: !c.selected });
        sendEvent(id, 'click');
      }}
      onContextMenu={(e) => {
        if (!has(c, 'MouseClicked') && !has(c, 'MousePressed')) return;
        e.preventDefault();
        sendMouse(id, e, { button: 3 });
      }}
    >
      {hasImage && !isMenu && <Icon name={c.icon!} />}
      {c.text && <span><Text text={c.text} /></span>}
      {isMenu && <span className="ui-arrow" />}
    </button>
  );
}

function CheckView({ id, c }: ViewProps) {
  const colors = useColors(c);
  const isRadio = c.kind === 'JRadioButton';
  const field = useFieldProps(id, c);
  return (
    <label className={`ui-check${c.enabled === false ? ' is-disabled' : ''}`} title={getTitle(c)} data-ui={id} style={{ ...getSize(c), ...colors }}>
      <input
        type={isRadio ? 'radio' : 'checkbox'} checked={c.selected ?? false} disabled={c.enabled === false} {...field} aria-label={c.text ? undefined : field['aria-label']}
        onChange={() => {
          components.change(id, { selected: isRadio || !c.selected });
          sendEvent(id, 'click');
        }}
      />
      {c.icon && hasIcon(c.icon) && <Icon name={c.icon} />}
      {c.text && <span><Text text={c.text} /></span>}
    </label>
  );
}

// ===== VALUES =====
/**
 * Text that the user is writing, or null.
 * A new value of MATLAB replaces it, but not if the user did not validate it yet: the other page can change the same field.
 */
function useDraft(id: number, value: string, isSame = (draft: string) => draft === value) {
  const [draft, setDraft] = useState<string | null>(null);
  const isKept = draft !== null && !isSame(draft) && document.activeElement?.getAttribute('data-ui') === String(id);
  const kept = useRef(isKept);
  kept.current = isKept;
  useEffect(() => {
    if (!kept.current) setDraft(null);
  }, [value]);
  return [draft, setDraft] as const;
}

/** The text is sent when the user validates it: Enter, or another control. */
function TextView({ id, c, isArea = false }: ViewProps & { isArea?: boolean }) {
  const colors = useColors(c);
  const text = c.text ?? '';
  const field = useFieldProps(id, c);
  const [draft, setDraft] = useDraft(id, text);
  /** MATLAB thinks that this field has the focus */
  const hasFocus = useRef(false);
  const send = (type: 'enter' | 'blur' | 'typed', value: string, params = {}) => {
    hasFocus.current = type !== 'blur';
    if (type !== 'typed') {
      components.change(id, { text: value });
      // Validated: a value of the other page can replace it
      setDraft(null);
    }
    sendEvent(id, type, { value, ...params }, type === 'typed' ? 'typed' : undefined);
  };
  const isTyped = has(c, 'KeyTyped') || has(c, 'KeyReleased');
  const props = {
    className: `ui-text${isArea ? ' is-area' : ''}`, 'data-ui': id, value: draft ?? text, disabled: c.enabled === false, readOnly: c.editable === false, title: getTitle(c),
    ...field, spellCheck: false, placeholder: c.placeholder,
    style: { ...colors, width: c.size && c.size[0] > 0 ? c.size[0] : undefined, minHeight: c.size && c.size[1] > 0 ? c.size[1] : undefined, textAlign: getAlign(c.align) } as CSSProperties,
    onChange: (e: { target: { value: string } }) => {
      setDraft(e.target.value);
      if (isTyped) send('typed', e.target.value, { character: e.target.value.slice(-1) || ' ' });
    },
    onBlur: () => {
      if (draft !== null && draft !== text) send('blur', draft);
      else {
        setDraft(null);
        // Nothing new, but the field was validated with Enter: without this, the menus of Brainstorm believe that the user is still writing
        if (hasFocus.current) {
          hasFocus.current = false;
          sendEvent(id, 'blur');
        }
      }
    },
  };
  if (isArea) return <textarea {...props} rows={typeof c.rows === 'number' && c.rows > 0 ? c.rows : 4} />;
  return (
    <input
      type="text" {...props}
      onKeyDown={(e) => {
        if (e.key === 'Enter') send('enter', draft ?? text);
        else if (e.key === 'Escape' && draft !== null) {
          e.stopPropagation();
          setDraft(null);
        }
      }}
    />
  );
}

function listenLinks(frame: HTMLIFrameElement, id: number): void {
  frame.contentDocument?.addEventListener('click', (e) => {
    const link = (e.target as Element).closest('a[href]');
    if (!link) return;
    e.preventDefault();
    const url = link.getAttribute('href')!;
    if (url.startsWith('#')) frame.contentDocument!.getElementById(url.slice(1))?.scrollIntoView();
    else sendEvent(id, 'link', { url });
  });
}

/** Text of a report or of the help. Isolated from the page: it cannot run anything. */
function EditorView({ id, c }: ViewProps) {
  if (!c.isHtml) return <TextView id={id} c={c} isArea />;
  // Without "allow-scripts": only the page can read the clicks
  return <iframe className="ui-html" title={c.tooltip ?? 'Text'} sandbox="allow-same-origin" srcDoc={c.text ?? ''} onLoad={(e) => listenLinks(e.currentTarget, id)} />;
}

function SpinnerView({ id, c }: ViewProps) {
  const field = useFieldProps(id, c);
  const [draft, setDraft] = useDraft(id, String(c.value ?? 0), (d) => d.trim() !== '' && Number(d) === c.value);
  const send = (text: string) => {
    const value = Number(text);
    const { min = -Infinity, max = Infinity } = c;
    if (text.trim() !== '' && (value < min || value > max)) {
      // Same as in Java: the old value comes back. Here with an explanation
      showToast(`This value must be ${Number.isFinite(min) && Number.isFinite(max) ? `between ${min} and ${max}` : Number.isFinite(min) ? `${min} or more` : `${max} or less`}.`);
      setDraft(null);
    } else if (!Number.isFinite(value)) {
      showToast(`"${text}" is not a number.`);
      setDraft(null);
    } else if (text.trim() !== '' && value !== c.value) {
      components.change(id, { value });
      setDraft(null);
      sendEvent(id, 'change', { value }, 'spinner');
    } else setDraft(null);
  };
  return (
    <input
      type="number" className="ui-text ui-spinner" data-ui={id} value={draft ?? c.value ?? 0} min={c.min} max={c.max} step={c.step} disabled={c.enabled === false} title={getTitle(c)} {...field}
      style={{ width: c.size && c.size[0] > 0 ? Math.max(48, c.size[0]) : undefined }}
      onChange={(e) => {
        setDraft(e.target.value);
        // Arrows of the control: the text is not being edited
        if (!(e.nativeEvent as InputEvent).inputType) send(e.target.value);
      }}
      onBlur={() => draft !== null && send(draft)}
      onKeyDown={(e) => e.key === 'Enter' && send(draft ?? String(c.value ?? 0))}
    />
  );
}

function SliderView({ id, c }: ViewProps) {
  const field = useFieldProps(id, c);
  const isDragging = useRef(false);
  const { value = 0, min = 0, max = 100 } = c;
  const send = (next: number, isMoving: boolean) => {
    components.change(id, { value: next });
    sendEvent(id, 'change', { value: next, isMoving }, 'slider');
  };
  /** Also when the system interrupts the movement: the last value must be sent as a final one */
  const stop = (e: { currentTarget: HTMLInputElement }) => {
    if (!isDragging.current) return;
    isDragging.current = false;
    send(Number(e.currentTarget.value), false);
  };
  return (
    <input
      type="range" className={`ui-slider${c.isVertical ? ' is-vertical' : ''}${c.isInverted ? ' is-inverted' : ''}`} data-ui={id} min={min} max={max} value={value}
      disabled={c.enabled === false} title={getTitle(c)} {...field}
      style={{ '--fill': `${(100 * (value - min)) / (max - min || 1)}%` } as CSSProperties}
      onPointerDown={() => void (isDragging.current = true)}
      onKeyDown={(e) => {
        // Same direction in all the browsers: Safari does not follow the direction of the slider
        const step = { ArrowLeft: 1, ArrowRight: -1 }[e.key];
        if (!c.isInverted || c.isVertical || step === undefined) return;
        e.preventDefault();
        const next = Math.max(min, Math.min(max, value + step));
        if (next !== value) send(next, false);
      }}
      onChange={(e) => send(Number(e.target.value), isDragging.current)}
      onPointerUp={stop}
      onPointerCancel={stop}
      onBlur={stop}
      onContextMenu={(e) => {
        if (!has(c, 'MouseClicked')) return;
        e.preventDefault();
        sendMouse(id, e, { button: 3 });
      }}
      onDoubleClick={(e) => has(c, 'MouseClicked') && sendMouse(id, e, { clicks: 2 })}
    />
  );
}

function ComboView({ id, c }: ViewProps) {
  const field = useFieldProps(id, c);
  const values = toList(c.values);
  const index = typeof c.index === 'number' ? c.index : -1;
  const text = c.edited ?? values[index]?.text ?? '';
  const [draft, setDraft] = useDraft(id, text);
  const style: CSSProperties = { minWidth: c.size && c.size[0] > 0 ? `min(${c.size[0]}px, 100%)` : undefined };
  const send = (next: number | string) => {
    components.change(id, typeof next === 'number' ? { index: next } : { edited: next });
    sendEvent(id, 'change', { value: next });
  };
  if (c.editable) {
    const validate = () => {
      if (draft !== null && draft !== text) send(draft);
      setDraft(null);
    };
    return (
      <>
        <input type="text" className="ui-text" list={`list-${id}`} data-ui={id} value={draft ?? text} disabled={c.enabled === false} title={getTitle(c)} {...field} style={style}
          onChange={(e) => setDraft(e.target.value)} onBlur={validate} onKeyDown={(e) => e.key === 'Enter' && validate()} />
        <datalist id={`list-${id}`}>{values.map((v, i) => <option key={i} value={v.text} />)}</datalist>
      </>
    );
  }
  return (
    <select className="ui-combo" data-ui={id} value={index} disabled={c.enabled === false} title={getTitle(c)} {...field} style={style} onChange={(e) => send(Number(e.target.value))}>
      {index < 0 && <option value={-1} />}
      {values.map((v, i) => <option key={i} value={i}>{plainText(v.text)}</option>)}
    </select>
  );
}

// ===== MENUS =====
function MenuView({ id, c }: ViewProps) {
  const [menu, setMenu] = useState<{ place: Place; items: Promise<MenuItem[]> } | null>(null);
  const button = useRef<HTMLButtonElement>(null);
  const open = () => {
    const box = button.current!.getBoundingClientRect();
    setMenu({ place: { x: box.left, y: box.bottom + 2 }, items: call<{ items: MenuItem[] }>('panel.menu', { id }).then((r) => toList(r.items)) });
  };
  return (
    <>
      <button
        type="button" ref={button} className="menubar-button ui-menu" data-ui={id} disabled={c.enabled === false} title={getTitle(c)} aria-haspopup="menu" aria-expanded={menu !== null}
        onMouseDown={(e) => e.preventDefault()}
        onPointerDown={(e) => {
          if (e.button !== 0) return;
          if (menu) setMenu(null);
          else open();
        }}
        onKeyDown={(e) => {
          if (!['Enter', ' ', 'ArrowDown'].includes(e.key)) return;
          e.preventDefault();
          open();
        }}
      >
        {plainText(c.text ?? '')}<span className="ui-arrow" />
      </button>
      {menu && <Menu items={menu.items} place={menu.place} onClose={() => setMenu(null)} />}
    </>
  );
}

// ===== CONTAINERS =====
function PanelView({ id, c }: ViewProps) {
  const colors = useColors(c);
  const { border } = c;
  const isList = ['JScrollPane', 'JToolBar', 'JMenuBar'].includes(c.kind);
  const content = <NamesContext value={getFieldNames(c.children, (child) => components.get(child))}>{isList ? c.children.map(render) : renderChildren(c, render)}</NamesContext>;
  const classes = [
    { JToolBar: 'ui-toolbar', JMenuBar: 'ui-menubar', JScrollPane: 'ui-scroll' }[c.kind] ?? 'ui-panel', c.isVertical && c.kind === 'JToolBar' ? 'is-vertical' : '',
    c.enabled === false ? 'is-disabled' : '',
  ].join(' ');
  const style: CSSProperties = { ...colors };
  if (c.size && c.kind !== 'JToolBar' && c.kind !== 'JMenuBar') Object.assign(style, getSize(c));
  if (border?.type === 'titled' && border.title.trim() !== '') {
    return (
      <fieldset className={`group ui-group ${classes}`} style={style} data-ui={id}>
        <legend style={border.titleColor && { color: textColor(border.titleColor) }}>{plainText(border.title)}</legend>
        <GroupContext value={plainText(border.title).trim()}>{content}</GroupContext>
      </fieldset>
    );
  }
  if (border?.type === 'empty') style.padding = border.insets.map((v) => `${v}px`).join(' ');
  return <div className={`${classes}${border && border.type !== 'empty' ? ' has-border' : ''}`} style={style} data-ui={id} title={getTitle(c)}>{content}</div>;
}

/** Black is the color of the page */
const getTabStyle = (color: number[] | undefined) => (color && color.length === 3 && Math.max(...color) > 0 ? { color: textColor(color) } : undefined);

function TabsView({ id, c }: ViewProps) {
  const titles = toList(c.titles);
  const icons = toList(c.icons);
  const colors = c.colors ?? [];
  const index = typeof c.index === 'number' ? c.index : 0;
  const select = (i: number) => {
    components.change(id, { index: i });
    sendEvent(id, 'change', { value: i });
  };
  const onKeyDown = (e: KeyboardEvent) => {
    const step = { ArrowLeft: -1, ArrowRight: 1 }[e.key];
    const next = index + (step ?? 0);
    if (!step || next < 0 || next >= titles.length || titles[next] === ' ') return;
    e.stopPropagation();
    select(next);
    (e.currentTarget.children[next] as HTMLElement).focus();
  };
  const current = c.children[index];
  return (
    <section className={`tools ui-tabs${c.isBottom ? ' is-bottom' : ''}`} data-ui={id}>
      <div className="tabs" role="tablist" onKeyDown={onKeyDown}>
        {titles.map((title, i) => (title === ' ' ? (
          <button key={i} type="button" className="tab-add" title="Add or remove panels" aria-label="Add or remove panels" onClick={() => void call('panel.tabs').catch(() => {})}>+</button>
        ) : (
          <button key={i} type="button" role="tab" aria-selected={i === index} tabIndex={i === index ? 0 : -1} onClick={() => select(i)} style={getTabStyle(colors[i])}>
            {icons[i] && hasIcon(icons[i]) && <Icon name={icons[i]} />}{plainText(title)}
          </button>
        )))}
      </div>
      <div className="tab-content" role="tabpanel" aria-label={titles[index]}><GroupContext value={plainText(titles[index] ?? '').trim()}>{current !== undefined && render(current)}</GroupContext></div>
    </section>
  );
}

function SplitView({ id, c }: ViewProps) {
  const [part, setPart] = useState(c.weight && c.weight > 0.05 && c.weight < 0.95 ? c.weight : 0.5);
  const box = useRef<HTMLDivElement>(null);
  const [first, second] = c.children;
  const change = (next: number) => setPart(Math.max(0.1, Math.min(0.9, next)));
  return (
    <div className={`ui-split${c.isVertical ? ' is-vertical' : ''}`} ref={box} data-ui={id}>
      <div style={{ flexGrow: part }}>{first !== undefined && render(first)}</div>
      <div
        className="ui-divider" role="separator" aria-orientation={c.isVertical ? 'horizontal' : 'vertical'}
        aria-label="Size of the two parts" aria-valuemin={10} aria-valuemax={90} aria-valuenow={Math.round(100 * part)} tabIndex={0}
        onKeyDown={(e) => {
          const step = { ArrowLeft: -0.05, ArrowRight: 0.05, ArrowUp: -0.05, ArrowDown: 0.05 }[e.key];
          if (!step || (c.isVertical ?? false) !== /Up|Down/.test(e.key)) return;
          e.preventDefault();
          e.stopPropagation();
          change(part + step);
        }}
        onPointerDown={(e) => e.currentTarget.setPointerCapture(e.pointerId)}
        onPointerMove={(e) => {
          if (!e.currentTarget.hasPointerCapture(e.pointerId)) return;
          const r = box.current!.getBoundingClientRect();
          change(c.isVertical ? (e.clientY - r.top) / r.height : (e.clientX - r.left) / r.width);
        }}
      />
      <div style={{ flexGrow: 1 - part }}>{second !== undefined && render(second)}</div>
    </div>
  );
}

export { getKey };
