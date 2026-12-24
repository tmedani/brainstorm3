// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import { create } from 'zustand';

type Theme = 'light' | 'dark';
const STORAGE_KEY = 'brainstorm-theme';

const saved = localStorage.getItem(STORAGE_KEY);
const system: Theme = matchMedia('(prefers-color-scheme: dark)').matches ? 'dark' : 'light';

export const useTheme = create<{ theme: Theme }>(() => ({ theme: saved === 'light' || saved === 'dark' ? saved : system }));

function apply(theme: Theme) {
  document.documentElement.dataset.theme = theme;
}
apply(useTheme.getState().theme);

export const toggleTheme = (): void => setTheme(useTheme.getState().theme === 'light' ? 'dark' : 'light');

export function setTheme(theme: Theme): void {
  localStorage.setItem(STORAGE_KEY, theme);
  // Before the figures are drawn again: they read the colors of the page
  apply(theme);
  useTheme.setState({ theme });
}
