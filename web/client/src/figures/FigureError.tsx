// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

/** Problem of only one figure: the others still work. */
export function FigureError({ message }: { message: string }) {
  return (
    <div className="figure-error" role="alert">
      <p>{message}</p>
    </div>
  );
}
