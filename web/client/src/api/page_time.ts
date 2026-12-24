// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

/** Name of this page, new at each load. Two pages can be open: the actions of the other one say nothing about the ones of this page */
export const PAGE = `p${Math.random().toString(36).slice(2, 12)}`;

/** Last action that MATLAB received: one time for each page. A number is for all the pages */
export type ActionTime = number | Record<string, number>;

/** Last action of this page that MATLAB received, 0 if there is none */
export const getActionTime = (time: ActionTime): number => (typeof time === 'number' ? time : (time[PAGE] ?? 0));
