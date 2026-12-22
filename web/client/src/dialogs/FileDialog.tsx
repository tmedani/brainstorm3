// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { useCallback, useEffect, useState } from 'react';
import { listFolder } from '../api/connection';
import { toList } from '../api/decode';
import type { FileAnswer, FileQuestion, FolderAnswer } from '../api/types';
import { Icon } from '../text/Icon';
import { Dialog } from './Dialog';

/** Files of the computer where MATLAB runs. */
export function FileDialog({ question, onAnswer }: { question: FileQuestion; onAnswer: (value: FileAnswer | null) => void }) {
  const filters = toList(question.filters);
  const isFolderOnly = question.target === 'dirs';
  const [folder, setFolder] = useState<FolderAnswer | null>(null);
  const [address, setAddress] = useState(question.path ?? '');
  const [selected, setSelected] = useState<string[]>([]);
  const [name, setName] = useState(question.isSave ? ((question.path ?? '').split(/[\\/]/).at(-1) ?? '') : '');
  const [iFilter, setFilter] = useState(question.iFilter ?? 1);
  const [error, setError] = useState('');

  const open = useCallback((path: string) => {
    listFolder(path).then((answer) => {
      setFolder(answer);
      setAddress(answer.path);
      setSelected([]);
      setError('');
    }, (err: Error) => setError(err.message));
  }, []);
  useEffect(() => open(question.path ?? ''), [open, question.path]);

  const join = (file: string) => (folder!.path.endsWith(folder!.separator) ? folder!.path + file : folder!.path + folder!.separator + file);
  const files = question.isSave ? (name.trim() ? [name.trim()] : []) : selected;
  const send = (list: string[]) => onAnswer({ files: list, iFilter });
  const validate = () => {
    if (!folder) return;
    if (files.length > 0) send(files.map(join));
    else if (question.target !== 'files') send([folder.path]);
  };
  const click = (entry: FolderAnswer['entries'][number], isMultiple: boolean) => {
    if (question.isSave) {
      if (!entry.isFolder) setName(entry.name);
      return;
    }
    if (isFolderOnly && !entry.isFolder) return;
    if (question.isMultiple && isMultiple) setSelected(selected.includes(entry.name) ? selected.filter((n) => n !== entry.name) : [...selected, entry.name]);
    else setSelected([entry.name]);
  };
  const canValidate = folder !== null && (files.length > 0 || question.target !== 'files');
  return (
    <Dialog title={question.title || (question.isSave ? 'Save file' : 'Open file')} className="file-dialog" onClose={() => onAnswer(null)} footer={
      <>
        <button type="button" className="button" onClick={() => onAnswer(null)}>Cancel</button>
        <button type="button" className="button is-primary" disabled={!canValidate} onClick={validate}>{question.isSave ? 'Save' : files.length === 0 && question.target !== 'files' ? 'Select this folder' : 'Open'}</button>
      </>
    }>
      <form className="file-address" onSubmit={(e) => {
        e.preventDefault();
        open(address);
      }}>
        <button type="button" className="tool-button" disabled={!folder?.parent} title="Parent folder" aria-label="Parent folder" onClick={() => open(folder!.parent!)}><Icon name="iconArrowUp" /></button>
        <input type="text" value={address} aria-label="Folder" onChange={(e) => setAddress(e.target.value)} />
      </form>
      {error && <p className="dialog-error" role="alert">{error}</p>}
      <div className="file-list" role="listbox" aria-label="Files" aria-multiselectable={question.isMultiple}>
        {folder?.entries.filter((e) => !e.name.startsWith('.') && (e.isFolder || !isFolderOnly)).map((entry) => (
          <button
            key={entry.name} type="button" role="option" aria-selected={selected.includes(entry.name)}
            onClick={(e) => click(entry, e.ctrlKey || e.metaKey)}
            onDoubleClick={() => (entry.isFolder ? open(join(entry.name)) : question.isSave ? undefined : send([join(entry.name)]))}
          >
            <Icon name={entry.isFolder ? 'iconFolderClose' : 'iconObject'} />{entry.name}
          </button>
        ))}
        {folder?.entries.length === 0 && <p className="process-empty">This folder is empty.</p>}
      </div>
      <div className="file-options">
        {question.isSave && <label>Name:<input type="text" value={name} onChange={(e) => setName(e.target.value)} onKeyDown={(e) => e.key === 'Enter' && canValidate && validate()} /></label>}
        {filters.length > 1 && (
          <label>Format:<select value={iFilter} onChange={(e) => setFilter(Number(e.target.value))}>{filters.map((f, i) => <option key={i} value={i + 1}>{f}</option>)}</select></label>
        )}
      </div>
    </Dialog>
  );
}
