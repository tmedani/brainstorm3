// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useMemo, useRef, useState } from 'react';
import { toList } from '../api/decode';
import type { ProcessForm, ProcessInfo, ProcessOption } from '../api/types';
import { runProcess, selectProcess } from '../state/actions';
import { setState, useStore } from '../state/store';
import { Label } from '../text/Label';
import { Dialog } from './Dialog';
import { FileDialog } from './FileDialog';
import { getDisabledClasses, getValues, type FileValue, type OptionValues, type RangeValue } from './process_options';

const GROUPS = [
  { id: 'input', title: 'Input options' }, { id: 'process', title: 'Process options' }, { id: 'output', title: 'Output options' },
] as const;

/** Selection of a process and of its options: "Pipeline editor" of the desktop version. */
export function ProcessDialog() {
  const window = useStore((s) => s.processWindow);
  if (!window) return null;
  const close = () => setState({ processWindow: null });
  return (
    <Dialog title="Pipeline editor" className="process-dialog" onClose={close} footer={
      <>
        {window.form && /^https?:\/\//.test(window.form.help) && <a className="button" href={window.form.help} target="_blank" rel="noopener noreferrer">Online tutorial</a>}
        <span className="spacer" />
        <button type="button" className="button" onClick={close}>Cancel</button>
        <button type="submit" form="process-form" className="button is-primary" disabled={!window.form}>Run</button>
      </>
    }>
      <ProcessList processes={window.processes} current={window.form?.name} />
      <div className="process-form">
        {window.form ? <Form key={window.form.name} form={window.form} values={window.values} />
          : <p className="tab-note">Select the process to run on {window.files.length === 1 ? 'this file' : `these ${window.files.length} files`}.</p>}
      </div>
    </Dialog>
  );
}

function ProcessList({ processes, current }: { processes: ProcessInfo[] | null; current: string | undefined }) {
  const [search, setSearch] = useState('');
  const [isAll, setIsAll] = useState(false);
  const groups = useMemo(() => {
    const words = search.toLowerCase().split(/\s+/).filter(Boolean);
    const map = new Map<string, ProcessInfo[]>();
    for (const p of processes ?? []) {
      const group = toList(p.group).join(' > ');
      const text = `${group} ${p.comment}`.toLowerCase();
      if ((!isAll && p.reason) || !words.every((w) => text.includes(w))) continue;
      if (!map.has(group)) map.set(group, []);
      map.get(group)!.push(p);
    }
    return [...map];
  }, [processes, search, isAll]);
  return (
    <div className="process-list">
      <input type="search" placeholder="Search a process" aria-label="Search a process" value={search} onChange={(e) => setSearch(e.target.value)} />
      <div className="process-names">
        {!processes && <p className="tab-note"><span className="spinner" />Reading the list…</p>}
        {processes && groups.length === 0 && <p className="tab-note">No process with this name.</p>}
        {groups.map(([group, list]) => (
          <details key={group} open={search !== '' || list.some((p) => p.name === current) || undefined}>
            <summary>{group}</summary>
            {list.map((p) => (
              <button key={p.name} type="button" className={p.isSeparator ? 'is-last' : ''} disabled={p.reason !== ''} title={[p.reason, p.path].filter(Boolean).join('\n') || undefined} aria-current={p.name === current || undefined} onClick={() => void selectProcess(p.name)}>{p.comment}</button>
            ))}
          </details>
        ))}
      </div>
      <label className="dialog-choice"><input type="checkbox" checked={isAll} onChange={() => setIsAll(!isAll)} /><span>Show the processes not available</span></label>
    </div>
  );
}

function Form({ form, values: lastValues }: { form: ProcessForm; values: OptionValues | undefined }) {
  const options = useMemo(() => toList(form.options), [form]);
  const [values, setValues] = useState<OptionValues>(() => lastValues ?? getValues(options));
  const disabled = getDisabledClasses(options, values);
  const isSent = useRef(false);
  const set = (name: string, value: unknown) => setValues((v) => ({ ...v, [name]: value }));
  return (
    <form
      id="process-form"
      onSubmit={(e) => {
        e.preventDefault();
        if (isSent.current) return;
        isSent.current = true;
        void runProcess(values);
      }}
    >
      <h3>{form.comment}</h3>
      {options.length === 0 && <p className="tab-note">This process has no options.</p>}
      {GROUPS.map(({ id, title }) => {
        const list = options.filter((o) => o.group === id);
        return list.length > 0 && (
          <fieldset key={id} className="group">
            <legend>{title}</legend>
            {list.map((o) => (
              <fieldset key={o.name} className="option" disabled={o.class !== '' && disabled.has(o.class.toLowerCase())}>
                <Option option={o} value={values[o.name]} onChange={(v) => set(o.name, v)} />
              </fieldset>
            ))}
          </fieldset>
        );
      })}
    </form>
  );
}

function Option({ option: o, value, onChange }: { option: ProcessOption; value: unknown; onChange: (value: unknown) => void }) {
  const labels = toList(o.labels);
  const choices = toList(o.values);
  const comment = <span className="option-label"><Label text={o.comment} /></span>;
  switch (o.kind) {
    case 'separator':
      return <hr />;
    case 'label':
      return <p className="option-text"><Label text={o.comment} /></p>;
    case 'text':
      return <label className="option-line">{comment}<input type="text" className="is-long" value={value as string} onChange={(e) => onChange(e.target.value)} /></label>;
    case 'textarea':
      return <label className="option-block">{comment}<textarea rows={8} spellCheck={false} value={value as string} onChange={(e) => onChange(e.target.value)} /></label>;
    case 'value':
      return <label className="option-line">{comment}<input type="text" inputMode="decimal" className="is-number" style={{ minWidth: `${Math.min(36, (value as string).length) + 2}ch` }} value={value as string} onChange={(e) => onChange(e.target.value)} /><span>{getUnits(o)}</span></label>;
    case 'range': {
      const range = value as RangeValue;
      return (
        <div className="option-line" role="group" aria-label={o.comment}>
          {comment}
          <input type="text" inputMode="decimal" className="is-number" aria-label="Start" disabled={range.isAll} value={range.start} onChange={(e) => onChange({ ...range, start: e.target.value })} />
          <span>-</span>
          <input type="text" inputMode="decimal" className="is-number" aria-label="Stop" disabled={range.isAll} value={range.stop} onChange={(e) => onChange({ ...range, stop: e.target.value })} />
          <span>{getUnits(o)}</span>
          {o.hasAll && <label className="option-check"><input type="checkbox" checked={range.isAll} onChange={() => onChange({ ...range, isAll: !range.isAll })} />All file</label>}
        </div>
      );
    }
    case 'checkbox':
      return <label className="option-check"><input type="checkbox" checked={Boolean(value)} onChange={(e) => onChange(e.target.checked)} />{comment}</label>;
    case 'radio':
    case 'radioline':
      return (
        <div className={o.kind === 'radioline' ? 'option-line' : 'option-block'} role="radiogroup" aria-label={o.comment || o.name}>
          {o.comment && comment}
          {labels.map((label, i) => (
            <label key={i} className="option-check"><input type="radio" name={o.name} checked={value === choices[i]} onChange={() => onChange(choices[i])} /><span><Label text={label} /></span></label>
          ))}
        </div>
      );
    case 'select':
      return (
        <label className="option-line">{comment}
          <select value={choices.indexOf(value as string)} onChange={(e) => onChange(choices[Number(e.target.value)])}>
            {labels.map((label, i) => <option key={i} value={i}>{label}</option>)}
          </select>
        </label>
      );
    case 'list': {
      const selected = value as string[];
      return (
        <div className="option-block" role="group" aria-label={o.comment}>
          {comment}
          <div className="option-list">
            {labels.map((label, i) => (
              <label key={i} className="option-check"><input type="checkbox" checked={selected.includes(String(choices[i]))} onChange={() => onChange(selected.includes(String(choices[i])) ? selected.filter((s) => s !== choices[i]) : [...selected, choices[i]])} />{label}</label>
            ))}
          </div>
        </div>
      );
    }
    case 'names':
      return (
        <label className="option-line">{comment}
          <input type="text" className="is-long" list={`names-${o.name}`} value={value as string} onChange={(e) => onChange(e.target.value)} />
          <datalist id={`names-${o.name}`}>{toList(o.choices).map((c) => <option key={c} value={c} />)}</datalist>
        </label>
      );
    case 'file':
      return <FileOption option={o} value={value as FileValue} onChange={onChange} />;
    case 'button':
      return <button type="button" className="button" disabled title="Not available in the browser yet"><Label text={o.comment} /></button>;
    default:
      return <p className="option-text">{comment} not available in the browser yet</p>;
  }
}

function FileOption({ option: o, value, onChange }: { option: ProcessOption; value: FileValue; onChange: (value: FileValue) => void }) {
  const [isOpen, setIsOpen] = useState(false);
  const { files } = value;
  return (
    <div className="option-line" role="group" aria-label={o.comment}>
      <span className="option-label"><Label text={o.comment} /></span>
      <input type="text" className="is-long" readOnly aria-label="File" title={files.join('\n')} value={files.length > 1 ? `[${files.length} files]` : (files[0] ?? '')} />
      <button type="button" className="button" aria-label="Browse" title="Browse" onClick={() => setIsOpen(true)}>…</button>
      {isOpen && (
        <FileDialog question={{ ...o.dialog!, iFilter: value.iFilter }} onAnswer={(answer) => {
          setIsOpen(false);
          if (answer) onChange({ files: toList(answer.files), iFilter: answer.iFilter });
        }} />
      )}
    </div>
  );
}

const getUnits = (o: ProcessOption) => ((o.units ?? '').trim() === 'list' || (o.units ?? '').trim() === 'optional' ? '' : (o.units ?? '').trim());
