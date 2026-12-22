// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import '@fontsource-variable/source-sans-3';
import './style/style.css';
import { createRoot } from 'react-dom/client';
import { App } from './App';
import { start } from './state/actions';
import './state/theme';

createRoot(document.getElementById('root')!).render(<App />);
void start();
