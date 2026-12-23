// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { closeNotice } from '../state/messages';
import { setState, useStore } from '../state/store';
import { Label } from '../text/Label';
import { plainText } from '../text/parse_label';
import { Dialog } from './Dialog';

/** Errors, warnings and information sent by MATLAB. */
export function Messages() {
  const notice = useStore((s) => s.notices[0]);
  const text = useStore((s) => s.text);
  const toast = useStore((s) => s.toast);
  return (
    <>
      {notice && (
        <Dialog key={notice.id} title={plainText(notice.title)} className={`is-small is-${notice.level}`} onClose={() => closeNotice(notice.id)}
          footer={(notice.buttons ?? [{ text: 'OK', run: () => {} }]).map((b, i, all) => (
            <button key={b.text} type="button" className={`button${i === all.length - 1 ? ' is-primary' : ''}`} onClick={() => {
              closeNotice(notice.id);
              b.run();
            }}>{b.text}</button>
          ))}>
          {notice.message && <p className="dialog-text"><Label text={notice.message} /></p>}
          {notice.link && <p className="dialog-text"><a href={notice.link} target="_blank" rel="noreferrer noopener">{notice.link}</a></p>}
          {notice.details && <details><summary>Details</summary><pre>{notice.details}</pre></details>}
        </Dialog>
      )}
      {text && !notice && (
        <Dialog title={text.title} className="text-dialog" onClose={() => setState({ text: null })}
          footer={<button type="button" className="button is-primary" onClick={() => setState({ text: null })}>Close</button>}>
          <pre>{text.text}</pre>
        </Dialog>
      )}
      {toast && <div className="toast" role="status">{toast}</div>}
    </>
  );
}

/** Same content as the progress window of the desktop version. */
export function ProgressBox() {
  const progress = useStore((s) => s.progress);
  if (!progress) return null;
  const isKnown = progress.stop > progress.start;
  const ratio = isKnown ? Math.max(0, Math.min(1, (progress.value - progress.start) / (progress.stop - progress.start))) : 0;
  return (
    <div className="progress" role="status" aria-live="polite">
      <strong>{plainText(progress.title)}</strong>
      <span>{plainText(progress.text)}</span>
      <div className={`progress-bar${isKnown ? '' : ' is-moving'}`} role="progressbar" aria-valuenow={isKnown ? Math.round(100 * ratio) : undefined} aria-label={plainText(progress.title)}>
        <div style={isKnown ? { width: `${100 * ratio}%` } : undefined} />
      </div>
    </div>
  );
}
