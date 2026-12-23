// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useRef, useState, type FormEvent } from 'react';
import { sendAnswer } from '../api/connection';
import { toList } from '../api/decode';
import type { FileAnswer, FormField, Question } from '../api/types';
import { run } from '../state/messages';
import { setState, useStore } from '../state/store';
import { Label } from '../text/Label';
import { plainText } from '../text/parse_label';
import { Dialog } from './Dialog';
import { FileDialog } from './FileDialog';

/** Question of MATLAB. The function that asked it waits for the answer. */
export function QuestionDialog() {
  const question = useStore((s) => s.question);
  const hasNotice = useStore((s) => s.notices.length > 0);
  const shown = useRef<Question | null>(null);
  // A message sent before the question is read first. A message that arrives later does not close the question.
  if (!question || (hasNotice && shown.current !== question)) return null;
  shown.current = question;
  const answer = (value: unknown) => {
    // The question stays if the answer did not arrive: MATLAB still waits for it
    const send = sendAnswer(question.id, value).then(() => setState((s) => (s.question?.id === question.id ? { question: null } : {})));
    void run(send, plainText(question.title));
  };
  // Other question: new window
  if (question.type === 'form') return <FormQuestion key={question.id} question={question} onAnswer={answer} />;
  return question.type === 'file' ? <FileDialog key={question.id} question={question} onAnswer={answer} />
    : <SimpleQuestion key={question.id} question={question} onAnswer={answer} />;
}

function toHex(color: string): [number, number, number] {
  return [1, 3, 5].map((i) => parseInt(color.slice(i, i + 2), 16) / 255) as [number, number, number];
}

/** Several fields in the same window. */
function FormQuestion({ question, onAnswer }: { question: Question; onAnswer: (value: unknown) => void }) {
  const fields = toList(question.fields);
  const [values, setValues] = useState<Record<string, string | number | boolean>>(() =>
    Object.fromEntries(fields.flatMap((f) => (f.kind === 'section' ? [] : [[f.name, f.value ?? '']]))));
  const [browsed, setBrowsed] = useState<Extract<FormField, { kind: 'path' }> | null>(null);
  const change = (name: string, value: string | number | boolean) => setValues((v) => ({ ...v, [name]: value }));
  const browse = (answer: FileAnswer | null) => {
    const file = toList(answer?.files)[0];
    if (browsed && file) change(browsed.name, file);
    setBrowsed(null);
  };
  return (
    <>
    <Dialog title={plainText(question.title)} className="is-form" onClose={() => onAnswer(null)} footer={
      <>
        <button type="button" className="button" onClick={() => onAnswer(null)}>Cancel</button>
        <button type="submit" form="question" className="button is-primary">OK</button>
      </>
    }>
      <form id="question" onSubmit={(e) => { e.preventDefault(); onAnswer(values); }}>
        {fields.map((f, i) => {
          const value = values[f.name];
          switch (f.kind) {
            case 'section':
              return <h3 key={i}>{f.label}</h3>;
            case 'check':
              return <label key={i} className="dialog-choice" title={f.help || undefined}><input type="checkbox" checked={Boolean(value)} onChange={(e) => change(f.name, e.target.checked)} /><span>{f.label}</span></label>;
            case 'select':
              return (
                <label key={i} className="dialog-line"><span>{f.label}</span>
                  <select value={Number(value)} onChange={(e) => change(f.name, Number(e.target.value))}>
                    {toList(f.choices).map((c, k) => <option key={c} value={k + 1}>{c}</option>)}
                  </select>
                </label>
              );
            case 'radio':
              return (
                <fieldset key={i} className="dialog-group">
                  <legend>{f.label}</legend>
                  {toList(f.choices).map((c, k) => (
                    <label key={c} className="dialog-choice"><input type="radio" name={f.name} checked={value === k + 1} onChange={() => change(f.name, k + 1)} /><span>{c}</span></label>
                  ))}
                </fieldset>
              );
            default:
              return (
                <div key={i} className="dialog-field">
                  <label htmlFor={`field-${f.name}`}>{f.label}</label>
                  <div className="dialog-path">
                    <input id={`field-${f.name}`} type="text" value={String(value)} onFocus={(e) => e.target.select()} onChange={(e) => change(f.name, e.target.value)} />
                    {f.kind === 'path' && <button type="button" className="button" aria-label={`Browse: ${f.label}`} title="Browse" onClick={() => setBrowsed(f)}>…</button>}
                  </div>
                </div>
              );
          }
        })}
      </form>
    </Dialog>
    {browsed && <FileDialog question={{ title: browsed.label.replace(/:$/, ''), target: browsed.target, path: String(values[browsed.name] ?? ''), filters: ['All files (*.*)'] }} onAnswer={browse} />}
    </>
  );
}

function SimpleQuestion({ question, onAnswer }: { question: Question; onAnswer: (value: unknown) => void }) {
  const { type } = question;
  const choices = toList(question.choices);
  const labels = toList(question.labels);
  const [values, setValues] = useState<string[]>(() => {
    const list = toList(question.values);
    return labels.map((_, i) => list[i] ?? '');
  });
  const [checked, setChecked] = useState<boolean[]>(() => {
    const list = toList(question.selected);
    return choices.map((_, i) => list[i] ?? false);
  });
  const [choice, setChoice] = useState<number>(() =>
    typeof question.default === 'number' ? question.default - 1 : Math.max(0, choices.indexOf(String(question.default ?? ''))));
  const [color, setColor] = useState('#1d5fd3');
  const title = plainText(question.title || 'Brainstorm');

  if (type === 'confirm' || type === 'question') {
    const buttons = toList(question.buttons);
    return (
      <Dialog title={title} className="is-small" onClose={() => onAnswer(null)} footer={buttons.map((b) => (
        <button key={b} type="button" className={`button${b === question.default ? ' is-primary' : ''}`} onClick={() => onAnswer(b)}>{b}</button>
      ))}>
        <p className="dialog-text"><Label text={question.message || labels.join('\n')} /></p>
      </Dialog>
    );
  }
  const submit = (e: FormEvent) => {
    e.preventDefault();
    if (type === 'input') onAnswer(values);
    else if (type === 'checkbox') onAnswer({ selected: checked });
    else if (type === 'radio') onAnswer(choice + 1);
    else if (type === 'combo') onAnswer(choices[choice]);
    else if (type === 'color') onAnswer(toHex(color));
  };
  const text = type === 'input' ? '' : question.message;
  return (
    <Dialog title={title} className="is-small" onClose={() => onAnswer(null)} footer={
      <>
        <button type="button" className="button" onClick={() => onAnswer(null)}>Cancel</button>
        {type !== 'hotkey' && <button type="submit" form="question" className="button is-primary">OK</button>}
      </>
    }>
      <form id="question" onSubmit={submit}>
        {text && <p className="dialog-text"><Label text={text} /></p>}
        {type === 'input' && labels.map((label, i) => (
          <label key={i} className="dialog-field">
            <Label text={label} />
            <input type="text" value={values[i]} onFocus={(e) => e.target.select()} onChange={(e) => setValues(values.map((v, k) => (k === i ? e.target.value : v)))} />
          </label>
        ))}
        {type === 'checkbox' && choices.map((c, i) => (
          <label key={i} className="dialog-choice"><input type="checkbox" checked={checked[i]} onChange={() => setChecked(checked.map((v, k) => (k === i ? !v : v)))} /><span><Label text={c} /></span></label>
        ))}
        {type === 'radio' && choices.map((c, i) => (
          <label key={i} className="dialog-choice"><input type="radio" name="choice" checked={choice === i} onChange={() => setChoice(i)} /><span><Label text={c} /></span></label>
        ))}
        {type === 'combo' && (
          <select value={choice} onChange={(e) => setChoice(Number(e.target.value))}>
            {choices.map((c, i) => <option key={i} value={i}>{plainText(c)}</option>)}
          </select>
        )}
        {type === 'color' && <input type="color" aria-label="Color" value={color} onChange={(e) => setColor(e.target.value)} />}
        {type === 'hotkey' && (
          <input type="text" readOnly aria-label="Press a key" placeholder="Press a key" onKeyDown={(e) => {
            if (['Tab', 'Escape', 'Shift', 'Control', 'Alt', 'Meta'].includes(e.key)) return;
            e.preventDefault();
            onAnswer(e.key.toLowerCase());
          }} />
        )}
      </form>
    </Dialog>
  );
}
