// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { parseLabel } from './parse_label';

/** Same as in Java: the tags are used only if the text starts with <HTML>. */
export function Text({ text }: { text: string }) {
  return /^\s*<html>/i.test(text) ? <Label text={text} /> : <>{text}</>;
}

/** Text of Brainstorm, with its simple tags (bold, italic, color, new line). */
export function Label({ text }: { text: string }) {
  return parseLabel(text).map((parts, i) => (
    <span key={i} className="label-line">
      {parts.map((p, k) => (
        <span
          key={k}
          className={p.color ? 'label-muted' : undefined}
          style={{ fontWeight: p.bold ? 600 : undefined, fontStyle: p.italic ? 'italic' : undefined, textDecoration: p.underline ? 'underline' : undefined, ...(p.shift && { verticalAlign: p.shift, fontSize: '0.75em', lineHeight: 0 }) }}
        >
          {p.text}
        </span>
      ))}
    </span>
  ));
}
