// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

export const FULL_MESSAGE = 'Brainstorm is already open in 4 pages of the web browser. Close one of them: this page then opens by itself.';

const TEXTS: Record<string, string> = {
  lost: 'The connection with Brainstorm is lost.',
  full: FULL_MESSAGE,
  stopped: 'Brainstorm is closed.',
  refused: 'This page is from an old session of Brainstorm. Use the new page, or type "brainstorm web" in MATLAB to open it.',
};

/** Why the figures of this page cannot change anymore */
export const getLostText = (session: string, reason: string): string => TEXTS[session] ?? (reason || 'MATLAB stopped.');
