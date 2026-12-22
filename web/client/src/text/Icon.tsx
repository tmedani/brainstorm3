// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

const files = import.meta.glob<string>('../icons/*.svg', { eager: true, query: '?url', import: 'default' });
const urls = new Map(Object.entries(files).map(([path, url]) => [path.slice('../icons/'.length, -'.svg'.length), url]));

// Icons with dark blue or black lines: brighter in the dark theme
const DARK = /Raw|Link|Flip|Zoom|Layout|Properties|Synchro|Reset|Filter|Rotate/;

/** Icon of Brainstorm, with its more detailed version on the screens that have a high resolution. */
export function Icon({ name, size = 16 }: { name: string; size?: number }) {
  const url = urls.get(name);
  if (!url) return <span className="icon-empty" style={{ width: size }} />;
  const url2 = urls.get(`${name}@2x`);
  return <img className={DARK.test(name) ? 'icon is-dark' : 'icon'} src={url} srcSet={url2 ? `${url} 1x, ${url2} 2x` : undefined} width={size} height={size} alt="" draggable={false} />;
}

export const hasIcon = (name: string) => urls.has(name);
