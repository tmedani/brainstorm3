// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import {
  BackSide, BufferAttribute, BufferGeometry, Camera as ThreeCamera, ClampToEdgeWrapping, DataTexture, DoubleSide, DynamicDrawUsage, FrontSide, InstancedBufferAttribute,
  InstancedBufferGeometry, LinearFilter, LinearSRGBColorSpace, Matrix4, Mesh as ThreeMesh, NearestFilter, PerspectiveCamera, Points, RGBAFormat, Scene, ShaderMaterial, Sphere,
  SphereGeometry, Vector2, Vector3, WebGLRenderer, type Object3D, type Side, type Texture,
} from 'three';
import type { MatlabArray } from '../api/decode';
import type { Camera } from '../api/types';
import { isSoftware, useDisplay, type GraphicsInfo, type GraphicsTest } from '../state/display';
import { getProjection, getScreenAxes, type Projection } from './camera';
import { getLineWidth, getTextBlock, type AxesView } from './canvas2d';
import { getEdgeColor, toRgba } from './colors';
import { getLinePoints, getMesh, getNormals, getVolume, type Mesh } from './geometry';
import type { GraphicObject } from './objects';
import { drawTextBlock, getTextBox, getTextOffset } from './text';

const MAX_LIGHTS = 8;
/** Values without color (NaN) */
const NO_VALUE = 1e30;
/** Lines, markers and texts are a little closer than the surfaces that contain them: part of the depth of the scene */
const NEARER = 0.004;

// Same projection for all the shaders: "toClip" converts the coordinates of the data
const PROJECTION = /* glsl */ `
  uniform mat4 toClip;
  uniform vec2 size;
`;

// ===== SURFACES =====
const FACE_VERTEX = /* glsl */ `
  ${PROJECTION}
  attribute vec4 rgba;
  attribute float value;
  varying vec4 vColor;
  varying float vValue;
  varying vec3 vNormal;
  varying vec3 vPoint;
  varying vec2 vUv;
  void main() {
    vColor = rgba;
    vValue = value;
    vNormal = normal;
    vPoint = position;
    vUv = uv;
    gl_Position = toClip * vec4(position, 1.);
  }
`;

// Light of MATLAB: ambient, diffuse, and specular with the exponent of the surface
const FACE_FRAGMENT = /* glsl */ `
  uniform int colorMode;          // 0: same color, 1: color of the vertices, 2: value in the colormap, 3: picture
  uniform vec3 color;
  uniform float opacity;
  uniform sampler2D map;
  uniform vec2 clim;
  uniform float mapSize;
  uniform sampler2D picture;
  uniform int lightMode;          // 0: none, 1: normals of the vertices, 2: normals of the faces
  uniform vec4 lights[${MAX_LIGHTS}];       // w = 0: direction, 1: position
  uniform vec3 lightColors[${MAX_LIGHTS}];
  uniform int nLights;
  uniform vec3 ambient;
  uniform vec3 toCamera;
  uniform vec4 strengths;         // diffuse, specular, exponent, color of the reflections
  varying vec4 vColor;
  varying float vValue;
  varying vec3 vNormal;
  varying vec3 vPoint;
  varying vec2 vUv;
  void main() {
    vec4 c = vec4(color, vColor.a);
    if (colorMode == 1) c = vColor;
    if (colorMode == 2) {
      if (vValue > ${NO_VALUE.toExponential()} * .01) discard;
      float i = clamp(floor((vValue - clim.x) / (clim.y - clim.x) * mapSize), 0., mapSize - 1.);
      c.rgb = texture2D(map, vec2((i + .5) / mapSize, .5)).rgb;
    }
    if (colorMode == 3) c = texture2D(picture, vUv);
    c.a *= opacity;
    if (c.a < .004) discard;
    if (lightMode > 0 && nLights > 0) {
      vec3 n = lightMode == 1 ? vNormal : cross(dFdx(vPoint), dFdy(vPoint));
      n = length(n) > 0. ? normalize(n) : toCamera;
      if (dot(n, toCamera) < 0.) n = -n;
      vec3 diffuse = vec3(0.);
      vec3 specular = vec3(0.);
      for (int i = 0; i < ${MAX_LIGHTS}; i++) {
        if (i >= nLights) break;
        vec3 l = normalize(lights[i].xyz - lights[i].w * vPoint);
        float d = dot(n, l);
        if (d > 0.) {
          diffuse += lightColors[i] * d;
          specular += lightColors[i] * pow(max(0., dot(reflect(-l, n), toCamera)), strengths.z);
        }
      }
      c.rgb = min(vec3(1.), c.rgb * (ambient + strengths.x * diffuse) + strengths.y * specular * mix(c.rgb, vec3(1.), strengths.w));
    }
    gl_FragColor = c;
  }
`;

// ===== LINES =====
// Each segment is a rectangle: the width of the lines of WebGL is always one pixel
const LINE_VERTEX = /* glsl */ `
  ${PROJECTION}
  uniform float width;
  uniform float nearer;
  attribute vec3 start;
  attribute vec3 stop;
  attribute vec4 startColor;
  attribute vec4 stopColor;
  varying vec4 vColor;
  varying float vSide;
  varying float vLength;
  void main() {
    vec4 a = toClip * vec4(start, 1.);
    vec4 b = toClip * vec4(stop, 1.);
    vec2 move = (b.xy - a.xy) * size * .5;
    float distance = length(move);
    vec2 along = distance > 0. ? move / distance : vec2(1., 0.);
    vec2 across = vec2(-along.y, along.x);
    float half1 = width * .5 + .5;
    vec4 p = position.x < .5 ? a : b;
    vec2 shift = across * position.y * half1 + along * (position.x < .5 ? -1. : 1.) * min(width * .25, .5);
    gl_Position = vec4(p.xy + shift / size * 2., p.z - nearer, 1.);
    vColor = position.x < .5 ? startColor : stopColor;
    vSide = position.y * half1;
    vLength = position.x * distance;
  }
`;
const LINE_FRAGMENT = /* glsl */ `
  uniform vec4 color;
  uniform bool isOwnColor;
  uniform float width;
  uniform vec4 dash;              // visible, hidden, visible, hidden: in pixels
  varying vec4 vColor;
  varying float vSide;
  varying float vLength;
  void main() {
    float total = dash.x + dash.y + dash.z + dash.w;
    if (total > 0.) {
      float p = mod(vLength, total);
      if ((p > dash.x && p < dash.x + dash.y) || p > dash.x + dash.y + dash.z) discard;
    }
    vec4 c = isOwnColor ? vec4(vColor.rgb, vColor.a * color.a) : color;
    // Smooth sides
    c.a *= clamp(width * .5 + .5 - abs(vSide), 0., 1.);
    if (c.a < .02) discard;
    gl_FragColor = c;
  }
`;

// ===== MARKERS =====
const POINT_VERTEX = /* glsl */ `
  ${PROJECTION}
  uniform float nearer;
  uniform float pointSize;
  attribute vec4 faceColor;
  attribute vec4 edgeColor;
  varying vec4 vFace;
  varying vec4 vEdge;
  void main() {
    gl_Position = toClip * vec4(position, 1.);
    gl_Position.z -= nearer;
    gl_PointSize = pointSize;
    vFace = faceColor;
    vEdge = edgeColor;
  }
`;
const POINT_FRAGMENT = /* glsl */ `
  uniform float pointSize;
  uniform float radius;
  uniform float lineWidth;
  uniform int shape;              // 0: circle, 1: square, 2: diamond, 3 to 6: triangles, 7: +, 8: x, 9: *, 10: point
  varying vec4 vFace;
  varying vec4 vEdge;
  float triangle(vec2 p) {
    return max(-p.y - .7 * radius, dot(vec2(abs(p.x), p.y), vec2(.862, .507)) - .507 * radius);
  }
  void main() {
    vec2 p = (gl_PointCoord - .5) * pointSize;
    p.y = -p.y;
    float d;
    if (shape == 1) d = max(abs(p.x), abs(p.y)) - .9 * radius;
    else if (shape == 2) d = (abs(p.x) + abs(p.y) - radius) * .707;
    else if (shape == 3) d = triangle(p);
    else if (shape == 4) d = triangle(-p);
    else if (shape == 5) d = triangle(vec2(p.y, p.x));
    else if (shape == 6) d = triangle(vec2(p.y, -p.x));
    else if (shape >= 7 && shape <= 9) {
      vec2 q = vec2(p.x + p.y, p.x - p.y) * .707;
      float plus = max(min(abs(p.x), abs(p.y)), max(abs(p.x), abs(p.y)) - radius);
      float cross = max(min(abs(q.x), abs(q.y)), max(abs(q.x), abs(q.y)) - radius);
      d = shape == 7 ? plus : shape == 8 ? cross : min(plus, cross);
      float a = clamp(lineWidth * .5 + .5 - d, 0., 1.) * vEdge.a;
      if (a < .05) discard;
      gl_FragColor = vec4(vEdge.rgb, a);
      return;
    } else if (shape == 10) {
      float a = clamp(max(1., radius / 3.) + .5 - length(p), 0., 1.) * vEdge.a;
      if (a < .05) discard;
      gl_FragColor = vec4(vEdge.rgb, a);
      return;
    } else d = length(p) - radius;
    float inside = clamp(.5 - d, 0., 1.) * vFace.a;
    float line = clamp(lineWidth * .5 + .5 - abs(d), 0., 1.) * vEdge.a;
    float a = line + inside * (1. - line);
    if (a < .05) discard;
    gl_FragColor = vec4((vEdge.rgb * line + vFace.rgb * inside * (1. - line)) / a, a);
  }
`;
const SHAPES: Record<string, number> = { o: 0, s: 1, square: 1, d: 2, diamond: 2, '^': 3, v: 4, '>': 5, '<': 6, '+': 7, x: 8, '*': 9, '.': 10 };

// ===== TEXTS =====
// All the texts of the axes are in the same picture
const TEXT_VERTEX = /* glsl */ `
  ${PROJECTION}
  uniform float nearer;
  attribute vec3 center;
  attribute vec2 corner;
  varying vec2 vUv;
  void main() {
    vec4 p = toClip * vec4(center, 1.);
    // Whole pixels: sharp characters
    vec2 pixel = floor((p.xy * .5 + .5) * size + .5) + corner;
    gl_Position = vec4(pixel / size * 2. - 1., p.z - nearer, 1.);
    vUv = uv;
  }
`;
const TEXT_FRAGMENT = /* glsl */ `
  uniform sampler2D picture;
  varying vec2 vUv;
  void main() {
    vec4 c = texture2D(picture, vUv);
    if (c.a < .03) discard;
    gl_FragColor = vec4(c.rgb / c.a, c.a);
  }
`;

/** Objects of WebGL for one object of MATLAB */
interface Item {
  meshes: Object3D[];
  version: number;
  key: string;
  /** Size of the object: the transparent surfaces are drawn from the inside to the outside */
  radius: number;
  center: Vector3;
  data: unknown[];
  /** Transparent faces: drawn from the farthest to the closest */
  sorted?: { geometry: BufferGeometry; positions: Float32Array; triangles: Uint32Array; direction?: readonly number[] };
}

/** Order of the triangles from the farthest to the closest, in linear time. */
export function sortTriangles(positions: ArrayLike<number>, triangles: ArrayLike<number>, toCamera: readonly number[], out: Uint32Array): void {
  const n = triangles.length / 3;
  const depths = new Float32Array(n);
  let min = Infinity;
  let max = -Infinity;
  for (let t = 0; t < n; t++) {
    let depth = 0;
    for (let k = 0; k < 3; k++) {
      const v = 3 * triangles[3 * t + k]!;
      depth += positions[v]! * toCamera[0]! + positions[v + 1]! * toCamera[1]! + positions[v + 2]! * toCamera[2]!;
    }
    if (!Number.isFinite(depth)) depth = 0;
    depths[t] = depth;
    if (depths[t]! < min) min = depths[t]!;
    if (depths[t]! > max) max = depths[t]!;
  }
  const LEVELS = 65535;
  const scale = max > min ? LEVELS / (max - min) : 0;
  const starts = new Uint32Array(LEVELS + 2);
  const levels = new Uint16Array(n);
  for (let t = 0; t < n; t++) starts[(levels[t] = Math.floor((depths[t]! - min) * scale)) + 1]!++;
  for (let i = 0; i <= LEVELS; i++) starts[i + 1]! += starts[i]!;
  for (let t = 0; t < n; t++) {
    const to = 3 * starts[levels[t]!]!++;
    for (let k = 0; k < 3; k++) out[to + k] = triangles[3 * t + k]!;
  }
}

interface SharedUniforms {
  toClip: { value: Matrix4 };
  size: { value: Vector2 };
  map: { value: Texture | null };
  mapSize: { value: number };
  clim: { value: Vector2 };
  lights: { value: number[] };
  lightColors: { value: number[] };
  nLights: { value: number };
  toCamera: { value: Vector3 };
  nearer: { value: number };
}

// ===== GRAPHICS CARD =====
let renderer: WebGLRenderer | null | undefined;
let onRestored: () => void = () => {};
/** After a loss, the browser can refuse a new canvas for some time: try again later (milliseconds) */
const RETRY = 10000;
let hasWorked = false;
let nextTry = 0;
/** Identifier of the newest program (shader) of three.js that was already used */
let lastProgram = -1;
const onePixel = new Uint8Array(4);
/** One material of each kind is kept: three.js deletes a program when no material uses it, and compiling it again is slow */
const kept = new Map<string, ShaderMaterial>();
function release(material: ShaderMaterial): void {
  (material.uniforms.picture?.value as Texture | undefined)?.dispose();
  const kind = `${material.transparent} ${material.side} ${material.fragmentShader}`;
  if (kept.has(kind)) return material.dispose();
  material.uniforms = {};
  kept.set(kind, material);
}
/** The graphics card can stop: called when the figures must be drawn again. */
export const onGraphicsRestored = (callback: () => void) => void (onRestored = callback);

/** One for all the figures: the web browsers limit their number. Null: no 3D graphics on this computer, or not now. */
function getRenderer(): WebGLRenderer | null {
  if (renderer === undefined && Date.now() >= nextTry) {
    try {
      const { isSmooth, isLowPower } = useDisplay.getState();
      renderer = new WebGLRenderer({ antialias: isSmooth, alpha: true, premultipliedAlpha: true, powerPreference: isLowPower ? 'low-power' : 'high-performance' });
      renderer.outputColorSpace = LinearSRGBColorSpace;
      renderer.setPixelRatio(1);
      renderer.autoClear = false;
      renderer.sortObjects = true;
      hasWorked = true;
      const current = renderer;
      kept.clear();
      current.domElement.addEventListener('webglcontextrestored', () => {
        kept.clear();
        onRestored();
      });
      // The browser does not always give the graphics card back: try again with another canvas
      current.domElement.addEventListener('webglcontextlost', () => setTimeout(() => {
        if (renderer !== current || !current.getContext().isContextLost()) return;
        restart(current);
      }, 2000));
    } catch {
      if (hasWorked) {
        renderer = undefined;
        nextTry = Date.now() + RETRY;
        setTimeout(() => onRestored(), RETRY);
      } else renderer = null;
    }
  }
  return renderer ?? null;
}
/** New canvas: the objects of the scenes stay, but the old renderer must not keep them */
function restart(current: WebGLRenderer): void {
  for (const scene of scenes) scene.release();
  current.dispose();
  kept.clear();
  renderer = undefined;
  onRestored();
}
useDisplay.subscribe((now, old) => {
  if (renderer && (now.isSmooth !== old.isSmooth || now.isLowPower !== old.isLowPower)) {
    const current = renderer;
    restart(current);
    // The web browser limits the number of canvas
    current.forceContextLoss();
  } else onRestored();
});

/** Null: no 3D graphics */
export function getGraphicsInfo(): GraphicsInfo | null {
  const gl = getRenderer()?.getContext();
  if (!gl || gl.isContextLost()) return null;
  const more = gl.getExtension('WEBGL_debug_renderer_info');
  const name = String(gl.getParameter(more ? more.UNMASKED_RENDERER_WEBGL : gl.RENDERER) ?? '');
  return { name, isSoftware: isSoftware(name), version: String(gl.getParameter(gl.VERSION) ?? ''), maxSize: Number(gl.getParameter(gl.MAX_TEXTURE_SIZE)) };
}

/** Draws a turning ball with 80 000 triangles, about the size of a cortex, and checks its colors. */
export async function testGraphics(output: HTMLCanvasElement, isCanceled: () => boolean = () => false): Promise<GraphicsTest | null> {
  const gl = getRenderer();
  if (!gl) return null;
  const { width, height } = output;
  const scene = new Scene();
  const camera = new PerspectiveCamera(30, width / height, 1, 10);
  camera.position.z = 4.5;
  const ball = new ThreeMesh(new SphereGeometry(1, 200, 200), new ShaderMaterial({
    vertexShader: 'varying vec3 n; varying vec3 p; void main() { n = normalMatrix * normal; p = position; gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0); }',
    fragmentShader: 'varying vec3 n; varying vec3 p; void main() { float s = 0.35 + 0.65 * max(0.0, normalize(n).z); gl_FragColor = vec4(s * (p.y > 0.0 ? vec3(0.9, 0.2, 0.15) : vec3(0.15, 0.4, 0.95)), 1.0); }',
  }));
  scene.add(ball);
  const context = gl.getContext();
  const canvas = gl.domElement;
  const target = output.getContext('2d')!;
  const read = (x: number, y: number) => {
    const pixel = new Uint8Array(4);
    context.readPixels(Math.round(x * width), Math.round(y * height), 1, 1, context.RGBA, context.UNSIGNED_BYTE, pixel);
    return [...pixel] as [number, number, number, number];
  };
  let isCorrect = true;
  let n = 0;
  let total = 0;
  try {
    // The first image also prepares the program of the graphics card: not measured
    for (let i = 0; i < 200 && total < 700; i++) {
      const start = performance.now();
      if (canvas.width < width || canvas.height < height) gl.setSize(Math.max(canvas.width, width), Math.max(canvas.height, height), false);
      gl.setViewport(0, 0, width, height);
      gl.setScissor(0, 0, width, height);
      gl.setScissorTest(true);
      gl.setClearColor(0x000000, 0);
      ball.rotation.y = i / 20;
      gl.clear(true, true, true);
      gl.render(scene, camera);
      const [top, bottom, corner] = [read(0.5, 0.65), read(0.5, 0.35), read(0.01, 0.01)];
      if (i > 0) {
        isCorrect &&= top[0] > 2 * top[2] && bottom[2] > 2 * bottom[0] && top[3] === 255 && corner[3] === 0;
        n++;
      }
      target.clearRect(0, 0, width, height);
      target.drawImage(canvas, 0, canvas.height - height, width, height, 0, 0, width, height);
      if (i > 0) total += performance.now() - start;
      // The page stays alive
      if (i % 5 === 0) await new Promise(requestAnimationFrame);
      // The window was closed, or the settings changed: another renderer
      if (isCanceled() || renderer !== gl) return null;
    }
  } finally {
    ball.geometry.dispose();
    ball.material.dispose();
  }
  return { isCorrect: isCorrect && !context.isContextLost(), rate: Math.round((1000 * n) / total) };
}

/** False: this browser has no 3D graphics. True: it has, but maybe they do not work now. */
export const isWebGL = (): boolean => getRenderer() !== null || hasWorked;

/** All the scenes of the page */
const scenes = new Set<Scene3D>();

/** 3D content of one axes. */
export class Scene3D {
  private readonly scene = new Scene();
  private readonly camera = new ThreeCamera();
  private readonly items = new Map<number, Item>();
  private texts: { mesh: ThreeMesh; key: string } | null = null;
  private mapSource: unknown = null;
  private readonly shared: SharedUniforms = {
    toClip: { value: new Matrix4() }, size: { value: new Vector2(1, 1) }, map: { value: null }, mapSize: { value: 256 }, clim: { value: new Vector2(0, 1) },
    lights: { value: new Array(4 * MAX_LIGHTS).fill(0) }, lightColors: { value: new Array(3 * MAX_LIGHTS).fill(0) }, nLights: { value: 0 },
    toCamera: { value: new Vector3(0, 0, 1) }, nearer: { value: NEARER },
  };

  /**
   * Draws the objects in the figure.
   *
   * @param ratio Pixels of the screen for each pixel of the page
   * @returns False if the graphics card does not work now: nothing was drawn
   */
  draw(ctx: CanvasRenderingContext2D | OffscreenCanvasRenderingContext2D, view: AxesView, camera: Camera, width: number, height: number, screenRatio: number, quality = 1): boolean {
    const gl = getRenderer();
    if (!gl || gl.getContext().isContextLost()) return false;
    scenes.add(this);
    const objects = [...view.graphics.walk(view.axes)];
    // Not larger than what the graphics card can draw
    const ratio = Math.min(screenRatio * quality, Math.max(screenRatio, gl.capabilities.maxTextureSize / Math.max(width, height)));
    this.update(view, objects, ratio);
    // Projection
    const w = Math.round(width * ratio);
    const h = Math.round(height * ratio);
    const projection = getProjection(camera, view.scale.box);
    this.setProjection(projection, width, height);
    this.shared.size.value.set(w, h);
    this.setLights(objects, view, camera);
    // The canvas is common to all the figures: it only becomes larger
    const canvas = gl.domElement;
    if (canvas.width < w || canvas.height < h) gl.setSize(Math.max(canvas.width, w), Math.max(canvas.height, h), false);
    gl.setViewport(0, 0, w, h);
    gl.setScissor(0, 0, w, h);
    gl.setScissorTest(true);
    gl.setClearColor(0x000000, 0);
    gl.clear(true, true, true);
    gl.render(this.scene, this.camera);
    // Some graphics drivers lose the first drawing with a new program (seen with Chrome 159 and NVIDIA): draw again
    const last = Math.max(-1, ...(gl.info.programs ?? []).map((p) => p.id));
    if (last > lastProgram) {
      lastProgram = last;
      gl.clear(true, true, true);
      gl.render(this.scene, this.camera);
    }
    // Reading one pixel: the browser waits for the end of the drawing. Without this, the copy was sometimes empty (same browser)
    const context = gl.getContext();
    context.readPixels(0, 0, 1, 1, context.RGBA, context.UNSIGNED_BYTE, onePixel);
    // It stopped during the drawing
    if (context.isContextLost()) return false;
    ctx.save();
    ctx.setTransform(1, 0, 0, 1, 0, 0);
    ctx.drawImage(canvas, 0, canvas.height - h, w, h, 0, 0, Math.round(width * screenRatio), Math.round(height * screenRatio));
    ctx.restore();
    return true;
  }

  /** The graphics card forgets the objects: they are sent again with the next drawing. */
  release(): void {
    this.scene.traverse((object) => {
      const { geometry, material } = object as Partial<ThreeMesh>;
      geometry?.dispose();
      for (const m of Array.isArray(material) ? material : material ? [material] : []) {
        ((m as ShaderMaterial).uniforms?.picture?.value as Texture | undefined)?.dispose();
        m.dispose();
      }
    });
    this.shared.map.value?.dispose();
  }

  private setProjection(p: Projection, width: number, height: number): void {
    // Depth: all the objects must be between the two limits
    let depth = 1e-9;
    for (const item of this.items.values()) {
      if (!item.meshes.some((m) => m.visible)) continue;
      const d = (item.center.x - p.target[0]) * p.toCamera[0] + (item.center.y - p.target[1]) * p.toCamera[1] + (item.center.z - p.target[2]) * p.toCamera[2];
      depth = Math.max(depth, Math.abs(d) + item.radius);
    }
    depth *= 1.05;
    const sx = (2 * p.zoomX) / width;
    const sy = (2 * p.zoomY) / height;
    const dot = (a: readonly number[]) => a[0]! * p.target[0] + a[1]! * p.target[1] + a[2]! * p.target[2];
    this.shared.toClip.value.set(
      sx * p.right[0], sx * p.right[1], sx * p.right[2], (2 * p.centerX) / width - 1 - sx * dot(p.right),
      sy * p.up[0], sy * p.up[1], sy * p.up[2], 1 - (2 * p.centerY) / height - sy * dot(p.up),
      -p.toCamera[0] / depth, -p.toCamera[1] / depth, -p.toCamera[2] / depth, dot(p.toCamera) / depth,
      0, 0, 0, 1,
    );
    // The front side is not the same when the camera turns: order of the transparent surfaces
    this.shared.toCamera.value.set(...p.toCamera);
    for (const { meshes, sorted } of this.items.values()) {
      if (!sorted || !meshes.some((m) => m.visible) || (sorted.direction && sorted.direction.every((v, i) => v === p.toCamera[i]))) continue;
      const index = sorted.geometry.getIndex()!;
      sortTriangles(sorted.positions, sorted.triangles, p.toCamera, index.array as Uint32Array);
      index.needsUpdate = true;
      sorted.direction = [...p.toCamera];
    }
  }

  private setLights(objects: GraphicObject[], view: AxesView, camera: Camera): void {
    const lights = objects.filter((o) => o.type === 'light').slice(0, MAX_LIGHTS);
    const { toCamera, target } = getScreenAxes(camera);
    lights.forEach((light, i) => {
      let position = light.list('position');
      // This light follows the camera: same as camlight('headlight') in figure_3d.m
      if (light.str('tag') === 'FrontLight') position = toCamera;
      const isLocal = light.str('style') === 'local';
      if (isLocal && light.str('tag') === 'FrontLight') position = position.map((v, k) => target[k]! + v);
      this.shared.lights.value.splice(4 * i, 4, position[0]!, position[1]!, position[2]!, isLocal ? 1 : 0);
      this.shared.lightColors.value.splice(3 * i, 3, ...(light.rgb('color') ?? [1, 1, 1]));
    });
    this.shared.nLights.value = lights.length;
    this.shared.clim.value.set(...view.clim);
  }

  // ===== UPDATE =====
  private update(view: AxesView, objects: GraphicObject[], ratio: number): void {
    if (this.mapSource !== view.map) {
      this.mapSource = view.map;
      this.shared.map.value?.dispose();
      const { size, colors } = view.map;
      const pixels = new Uint8Array(4 * size);
      for (let i = 0; i < size; i++) pixels.set([colors[3 * i]!, colors[3 * i + 1]!, colors[3 * i + 2]!, 255], 4 * i);
      const texture = new DataTexture(pixels, size, 1, RGBAFormat);
      texture.needsUpdate = true;
      this.shared.map.value = texture;
      this.shared.mapSize.value = size;
    }
    const visible = new Set<number>();
    objects.forEach((object, order) => {
      if (!['patch', 'surface', 'line'].includes(object.type)) return;
      visible.add(object.h);
      // The flat colors depend on the colormap and its limits
      const isFlat = object.str('facecolor') === 'flat' || ['flat', 'interp'].includes(object.str('edgecolor')) || object.type === 'surface' || object.str('markerfacecolor') === 'flat';
      const key = `${ratio}${isFlat ? ` ${view.clim} ${this.shared.map.value!.id}` : ''}`;
      let item = this.items.get(object.h);
      if (!item || item.version !== object.version || item.key !== key) {
        item = this.updateItem(object, item, view, ratio);
        item.version = object.version;
        item.key = key;
        this.items.set(object.h, item);
      }
      item.meshes.forEach((mesh, i) => {
        mesh.visible = true;
        const { layer } = mesh.userData as { layer?: 'opaque' | 'back' | 'front' };
        // Transparent surfaces: back sides from the outside to the inside, and then front sides from the inside to the outside
        mesh.renderOrder = layer === 'back' ? 1e6 - item.radius * 1e3 : layer === 'front' ? 2e6 + item.radius * 1e3 : order * 10 + i;
      });
    });
    for (const [h, item] of this.items) {
      if (visible.has(h)) continue;
      if (view.graphics.get(h)) {
        for (const mesh of item.meshes) mesh.visible = false;
      } else {
        this.removeItem(item);
        this.items.delete(h);
      }
    }
    this.updateTexts(view, objects.filter((o) => o.type === 'text' && o.str('units') === 'data'), ratio);
  }

  private removeItem(item: Item): void {
    for (const mesh of item.meshes) {
      this.scene.remove(mesh);
      const { geometry, material } = mesh as ThreeMesh<BufferGeometry, ShaderMaterial>;
      geometry.dispose();
      release(material);
    }
  }

  private add(item: Item, mesh: ThreeMesh | Points, layer: 'opaque' | 'back' | 'front'): void {
    // Points that were removed are NaN: three.js cannot compute the sphere around the object
    const positions = mesh.geometry.getAttribute('position').array as Float32Array;
    if (positions.some(Number.isNaN)) mesh.geometry.boundingSphere = new Sphere();
    mesh.frustumCulled = false;
    mesh.matrixAutoUpdate = false;
    mesh.userData.layer = layer;
    item.meshes.push(mesh);
    this.scene.add(mesh);
  }

  private makeMaterial(vertexShader: string, fragmentShader: string, uniforms: Record<string, { value: unknown }>, isTransparent: boolean, side: Side = DoubleSide): ShaderMaterial {
    return new ShaderMaterial({
      vertexShader, fragmentShader, side, transparent: isTransparent, uniforms: { ...this.shared, ...uniforms } as ShaderMaterial['uniforms'],
    });
  }

  private updateItem(object: GraphicObject, old: Item | undefined, view: AxesView, ratio: number): Item {
    const mesh = object.type === 'line' ? null : getMesh(object);
    const positions = mesh ? mesh.positions : getLinePoints(object);
    // Same surface with other colors: only the colors are sent to the graphics card
    if (old && mesh && this.updateColors(object, old, mesh, view, ratio)) return old;
    if (old) this.removeItem(old);
    const item: Item = { meshes: [], version: 0, key: '', data: [], ...getSphere(positions) };
    if (mesh) {
      this.addFaces(item, object, mesh, view);
      this.addEdges(item, object, mesh, view, ratio);
      item.data = [mesh, getStructure(object), ratio];
    } else {
      this.addLine(item, object, positions, ratio);
    }
    this.addMarkers(item, object, positions, view, ratio);
    return item;
  }

  // ===== FACES =====
  private updateColors(object: GraphicObject, item: Item, mesh: Mesh, view: AxesView, ratio: number): boolean {
    // The width of the edges depends on the pixels of the screen
    if (item.data[0] !== mesh || item.data[1] !== getStructure(object) || item.data[2] !== ratio || object.type !== 'patch' || object.get('facecolor') !== 'interp') return false;
    if (object.str('marker') !== 'none' || ['interp', 'flat'].includes(object.str('edgecolor'))) return false;
    const colors = getVertexColors(object, mesh, view);
    if (!colors) return false;
    let isUpdated = false;
    for (const part of item.meshes) {
      // Edges
      if (part.userData.colors === undefined) continue;
      // Values before and RGB colors now, or the opposite: the faces must be created again
      if (part.userData.colors !== colors.name) return false;
      const attribute = (part as ThreeMesh<BufferGeometry, ShaderMaterial>).geometry.getAttribute(colors.name) as BufferAttribute;
      if (attribute.array.length !== colors.values.length || colors.isTransparent !== part.userData.isTransparent) return false;
      attribute.array.set(colors.values);
      attribute.needsUpdate = true;
      isUpdated = true;
    }
    return isUpdated;
  }

  private addFaces(item: Item, object: GraphicObject, mesh: Mesh, view: AxesView): void {
    const faceColor = object.get('facecolor');
    if (faceColor === 'none' || mesh.triangles.length === 0) return;
    const geometry = new BufferGeometry();
    const uniforms: Record<string, { value: unknown }> = {
      colorMode: { value: 0 }, color: { value: new Vector3() }, opacity: { value: 1 }, picture: { value: null }, lightMode: { value: 0 },
      ambient: { value: new Vector3(...(view.axes.rgb('ambientlightcolor') ?? [1, 1, 1])).multiplyScalar(object.num('ambientstrength')) },
      strengths: { value: [object.num('diffusestrength'), object.num('specularstrength'), object.num('specularexponent'), object.num('specularcolorreflectance')] },
    };
    const lighting = object.str('facelighting');
    uniforms.lightMode!.value = lighting === 'none' ? 0 : lighting === 'flat' ? 2 : 1;
    const alpha = object.get('facealpha');
    uniforms.opacity!.value = typeof alpha === 'number' ? alpha : 1;
    let isTransparent = typeof alpha === 'number' && alpha < 1;
    if (isTransparent && alpha === 0) return;
    const normals = getOwnNormals(object, mesh) ?? (uniforms.lightMode!.value === 1 ? getNormals(mesh) : null);
    const isPicture = faceColor === 'texturemap';
    const colors = isPicture ? null : getVertexColors(object, mesh, view);
    if (isPicture) {
      const picture = getPicture(object, view);
      if (!picture) return;
      uniforms.picture!.value = picture.texture;
      uniforms.colorMode!.value = 3;
      isTransparent ||= picture.isTransparent;
    } else if (Array.isArray(faceColor)) {
      (uniforms.color!.value as Vector3).fromArray(faceColor as number[]);
    } else {
      uniforms.colorMode!.value = colors?.name === 'value' ? 2 : 1;
    }
    isTransparent ||= colors?.isTransparent ?? false;
    if (colors?.isPerFace) {
      // One color for each face: the vertices are not shared
      const n = mesh.triangles.length;
      const expand = (source: ArrayLike<number>, size: number) => {
        const out = new Float32Array(n * size);
        for (let i = 0; i < n; i++) for (let k = 0; k < size; k++) out[i * size + k] = source[mesh.triangles[i]! * size + k]!;
        return out;
      };
      geometry.setAttribute('position', new BufferAttribute(expand(mesh.positions, 3), 3));
      if (normals) geometry.setAttribute('normal', new BufferAttribute(expand(normals, 3), 3));
    } else {
      geometry.setAttribute('position', new BufferAttribute(mesh.positions, 3));
      geometry.setIndex(new BufferAttribute(mesh.triangles, 1));
      if (normals) geometry.setAttribute('normal', new BufferAttribute(normals, 3));
      if (mesh.uv) geometry.setAttribute('uv', new BufferAttribute(mesh.uv, 2));
    }
    const count = geometry.getAttribute('position').count;
    if (colors) {
      const attribute = colors.name === 'value' ? new BufferAttribute(colors.values, 1) : new BufferAttribute(colors.values, 4, true);
      attribute.setUsage(DynamicDrawUsage);
      geometry.setAttribute(colors.name, attribute);
    }
    // Opacity of the vertices when the color is the same everywhere
    if (colors?.name !== 'rgba') geometry.setAttribute('rgba', new BufferAttribute(new Uint8Array(4 * count).fill(255), 4, true));
    if (isTransparent && !isPicture) {
      const positions = geometry.getAttribute('position').array as Float32Array;
      const triangles = colors?.isPerFace ? Uint32Array.from({ length: count }, (_, i) => i) : Uint32Array.from(mesh.triangles);
      geometry.setIndex(new BufferAttribute(triangles.slice(), 1).setUsage(DynamicDrawUsage));
      item.sorted = { geometry, positions, triangles };
    }
    const make = (side: Side, layer: 'opaque' | 'back' | 'front') => {
      const material = this.makeMaterial(FACE_VERTEX, FACE_FRAGMENT, uniforms, isTransparent, side);
      // The edges are in front of their own faces
      material.polygonOffset = true;
      material.polygonOffsetFactor = 1;
      material.polygonOffsetUnits = 1;
      material.depthWrite = !isTransparent;
      const part = new ThreeMesh(geometry, material);
      part.userData.isTransparent = colors?.isTransparent;
      part.userData.colors = colors?.name;
      this.add(item, part, layer);
    };
    if (!isTransparent) {
      make(DoubleSide, 'opaque');
    } else if (isPicture || mesh.uv) {
      make(DoubleSide, 'front');
    } else {
      const isInverted = getVolume(mesh) < 0;
      make(isInverted ? FrontSide : BackSide, 'back');
      make(isInverted ? BackSide : FrontSide, 'front');
    }
  }

  // ===== EDGES AND LINES =====
  private addSegments(item: Item, start: Float32Array, stop: Float32Array, options: { color: number[] | null; colors?: [Uint8Array, Uint8Array]; alpha: number; width: number; style: string; isEdge: boolean }): void {
    if (start.length === 0) return;
    const geometry = new InstancedBufferGeometry();
    geometry.setAttribute('position', new BufferAttribute(new Float32Array([0, -1, 0, 1, -1, 0, 1, 1, 0, 0, 1, 0]), 3));
    geometry.setIndex([0, 1, 2, 0, 2, 3]);
    geometry.setAttribute('start', new InstancedBufferAttribute(start, 3));
    geometry.setAttribute('stop', new InstancedBufferAttribute(stop, 3));
    if (options.colors) {
      geometry.setAttribute('startColor', new InstancedBufferAttribute(options.colors[0], 4, true));
      geometry.setAttribute('stopColor', new InstancedBufferAttribute(options.colors[1], 4, true));
    }
    geometry.instanceCount = start.length / 3;
    const { width } = options;
    const dash = { '--': [6, 4, 0, 0], ':': [1.5, 2.5, 0, 0], '-.': [6, 3, 1.5, 3] }[options.style] ?? [0, 0, 0, 0];
    const material = this.makeMaterial(LINE_VERTEX, LINE_FRAGMENT, {
      width: { value: width }, color: { value: [...(options.color ?? [0, 0, 0]), options.alpha] }, isOwnColor: { value: options.colors !== undefined },
      dash: { value: dash.map((d) => d * Math.max(1, width)) },
      ...(options.isEdge ? { nearer: { value: 1e-5 } } : {}),
    }, true);
    this.add(item, new ThreeMesh(geometry, material), 'opaque');
  }

  private addEdges(item: Item, object: GraphicObject, mesh: Mesh, view: AxesView, ratio: number): void {
    const edgeColor = object.get('edgecolor');
    if (edgeColor === 'none' || object.str('linestyle') === 'none' || mesh.edges.length === 0) return;
    const n = mesh.edges.length / 2;
    const start = new Float32Array(3 * n);
    const stop = new Float32Array(3 * n);
    const { positions: p, edges } = mesh;
    for (let i = 0; i < n; i++) {
      for (let k = 0; k < 3; k++) {
        start[3 * i + k] = p[3 * edges[2 * i]! + k]!;
        stop[3 * i + k] = p[3 * edges[2 * i + 1]! + k]!;
      }
    }
    let colors: [Uint8Array, Uint8Array] | undefined;
    if (!Array.isArray(edgeColor)) {
      const rgba = getRgbaOfVertices(object, view, p.length / 3);
      if (!rgba) return;
      colors = [new Uint8Array(4 * n), new Uint8Array(4 * n)];
      for (let i = 0; i < n; i++) {
        for (let k = 0; k < 4; k++) {
          colors[0][4 * i + k] = rgba[4 * edges[2 * i]! + k]!;
          colors[1][4 * i + k] = rgba[4 * edges[2 * i + (edgeColor === 'flat' ? 0 : 1)]! + k]!;
        }
      }
    }
    const edgeAlpha = object.get('edgealpha');
    this.addSegments(item, start, stop, {
      color: Array.isArray(edgeColor) ? (edgeColor as number[]) : null, colors, alpha: typeof edgeAlpha === 'number' ? edgeAlpha : 1,
      width: getLineWidth(object) * ratio, style: object.str('linestyle'), isEdge: object.get('facecolor') !== 'none',
    });
  }

  private addLine(item: Item, line: GraphicObject, points: Float32Array, ratio: number): void {
    if (line.str('linestyle') === 'none' || line.get('color') === 'none') return;
    const n = points.length / 3;
    const start = new Float32Array(3 * Math.max(0, n - 1));
    const stop = new Float32Array(start.length);
    let count = 0;
    for (let i = 0; i + 1 < n; i++) {
      let isValid = true;
      for (let k = 0; k < 6; k++) if (!Number.isFinite(points[3 * i + k]!)) isValid = false;
      if (!isValid) continue;
      for (let k = 0; k < 3; k++) {
        start[3 * count + k] = points[3 * i + k]!;
        stop[3 * count + k] = points[3 * i + 3 + k]!;
      }
      count++;
    }
    this.addSegments(item, start.slice(0, 3 * count), stop.slice(0, 3 * count), {
      color: line.rgb('color'), alpha: 1, width: getLineWidth(line) * ratio, style: line.str('linestyle'), isEdge: false,
    });
  }

  // ===== MARKERS =====
  private addMarkers(item: Item, object: GraphicObject, positions: Float32Array, view: AxesView, ratio: number): void {
    const marker = object.str('marker');
    if (marker === '' || marker === 'none' || positions.length === 0) return;
    const n = positions.length / 3;
    const own = object.type === 'line' ? null : getRgbaOfVertices(object, view, n);
    const base = object.type === 'line' ? object.rgb('color') : object.rgb('edgecolor');
    const getColors = (name: string) => {
      const out = new Uint8Array(4 * n);
      const value = object.get(name);
      if (value === 'flat') {
        if (own) out.set(own);
        return out;
      }
      const rgb = getEdgeColor(object, name, base);
      if (rgb) for (let i = 0; i < n; i++) out.set([255 * rgb[0]!, 255 * rgb[1]!, 255 * rgb[2]!, 255], 4 * i);
      return out;
    };
    const geometry = new BufferGeometry();
    geometry.setAttribute('position', new BufferAttribute(positions, 3));
    geometry.setAttribute('faceColor', new BufferAttribute(getColors('markerfacecolor'), 4, true));
    geometry.setAttribute('edgeColor', new BufferAttribute(getColors('markeredgecolor'), 4, true));
    const radius = (object.num('markersize') * 96 * ratio) / 72 / 2;
    const lineWidth = getLineWidth(object) * ratio;
    const material = this.makeMaterial(POINT_VERTEX, POINT_FRAGMENT, {
      radius: { value: radius }, lineWidth: { value: lineWidth }, pointSize: { value: Math.ceil(2 * radius + lineWidth + 3) }, shape: { value: SHAPES[marker] ?? 0 },
    }, true);
    material.depthWrite = true;
    this.add(item, new Points(geometry, material), 'opaque');
  }

  // ===== TEXTS =====
  private updateTexts(view: AxesView, objects: GraphicObject[], ratio: number): void {
    const key = `${ratio} ${view.figureHeight} ${objects.map((o) => `${o.h}.${o.version}`).join(' ')}`;
    if (this.texts?.key === key) return;
    if (this.texts) {
      this.scene.remove(this.texts.mesh);
      const material = this.texts.mesh.material as ShaderMaterial;
      release(material);
      this.texts.mesh.geometry.dispose();
      this.texts = null;
    }
    if (objects.length === 0) return;
    const canvas = document.createElement('canvas');
    let ctx = canvas.getContext('2d')!;
    // Position of each text in the picture: one line after the other
    const blocks = objects.map((object) => {
      const block = getTextBlock(ctx, object, view.figureHeight);
      const angle = (object.num('rotation') * Math.PI) / 180;
      return { object, block, angle, box: getTextBox(block, object.str('horizontalalignment'), object.str('verticalalignment'), angle), x: 0, y: 0 };
    }).filter((b) => b.block.width > 0);
    if (blocks.length === 0) return;
    const WIDTH = Math.min(4096, Math.max(1024, Math.ceil(Math.max(...blocks.map((b) => b.box.width)) * ratio) + 8));
    let x = 0;
    let y = 0;
    let lineHeight = 0;
    for (const item of blocks) {
      const w = Math.ceil(item.box.width * ratio) + 4;
      const h = Math.ceil(item.box.height * ratio) + 4;
      if (x + w > WIDTH) {
        x = 0;
        y += lineHeight;
        lineHeight = 0;
      }
      item.x = x;
      item.y = y;
      x += w;
      lineHeight = Math.max(lineHeight, h);
    }
    canvas.width = WIDTH;
    canvas.height = Math.min(8192, y + lineHeight);
    ctx = canvas.getContext('2d', { willReadFrequently: true })!;
    ctx.scale(ratio, ratio);
    const n = blocks.length;
    const center = new Float32Array(12 * n);
    const corner = new Float32Array(8 * n);
    const uv = new Float32Array(8 * n);
    const index = new Uint32Array(6 * n);
    blocks.forEach(({ object, block, angle, box, x: left, y: top }, i) => {
      const rgb = object.rgb('color') ?? [0, 0, 0];
      ctx.fillStyle = `rgb(${rgb.map((c) => Math.round(255 * c)).join(' ')})`;
      const horizontal = object.str('horizontalalignment');
      ctx.save();
      ctx.translate((left + 2) / ratio - box.left, (top + 2) / ratio - box.top);
      if (angle) ctx.rotate(-angle);
      drawTextBlock(ctx, block, ...getTextOffset(block, horizontal, object.str('verticalalignment')), horizontal);
      ctx.restore();
      const w = Math.ceil(box.width * ratio) + 4;
      const h = Math.ceil(box.height * ratio) + 4;
      const x0 = Math.round(box.left * ratio) - 2;
      const y0 = -Math.round(box.top * ratio) + 2;
      const position = object.list('position');
      for (let k = 0; k < 4; k++) {
        const isRight = k === 1 || k === 2;
        const isBottom = k >= 2;
        center.set([position[0] ?? 0, position[1] ?? 0, position[2] ?? 0], 3 * (4 * i + k));
        corner.set([x0 + (isRight ? w : 0), y0 - (isBottom ? h : 0)], 2 * (4 * i + k));
        uv.set([(left + (isRight ? w : 0)) / canvas.width, (top + (isBottom ? h : 0)) / canvas.height], 2 * (4 * i + k));
      }
      index.set([4 * i, 4 * i + 1, 4 * i + 2, 4 * i, 4 * i + 2, 4 * i + 3], 6 * i);
    });
    const pixels = ctx.getImageData(0, 0, canvas.width, canvas.height);
    const data = new Uint8Array(pixels.data.buffer);
    // Colors multiplied by the opacity: no dark line around the characters
    for (let i = 0; i < data.length; i += 4) for (let k = 0; k < 3; k++) data[i + k] = (data[i + k]! * data[i + 3]!) / 255;
    const picture = new DataTexture(data, canvas.width, canvas.height, RGBAFormat);
    picture.minFilter = LinearFilter;
    picture.magFilter = NearestFilter;
    picture.needsUpdate = true;
    const geometry = new BufferGeometry();
    geometry.setAttribute('position', new BufferAttribute(new Float32Array(12 * n), 3));
    geometry.setAttribute('center', new BufferAttribute(center, 3));
    geometry.setAttribute('corner', new BufferAttribute(corner, 2));
    geometry.setAttribute('uv', new BufferAttribute(uv, 2));
    geometry.setIndex(new BufferAttribute(index, 1));
    const material = this.makeMaterial(TEXT_VERTEX, TEXT_FRAGMENT, { picture: { value: picture }, nearer: { value: 2 * NEARER } }, true);
    material.depthWrite = false;
    const mesh = new ThreeMesh(geometry, material);
    mesh.frustumCulled = false;
    mesh.matrixAutoUpdate = false;
    mesh.renderOrder = 3e6;
    this.scene.add(mesh);
    this.texts = { mesh, key };
  }

  dispose(): void {
    scenes.delete(this);
    for (const item of this.items.values()) this.removeItem(item);
    this.items.clear();
    if (this.texts) {
      const material = this.texts.mesh.material as ShaderMaterial;
      release(material);
      this.texts.mesh.geometry.dispose();
    }
    this.shared.map.value?.dispose();
  }
}

// ===== COLORS OF THE VERTICES =====
/** Properties that change the objects of WebGL, not only their colors */
const getStructure = (object: GraphicObject): string =>
  ['facecolor', 'edgecolor', 'facealpha', 'edgealpha', 'facelighting', 'linestyle', 'linewidth', 'marker', 'ambientstrength', 'diffusestrength', 'specularstrength', 'specularexponent']
    .map((name) => String(object.get(name))).join('|') + (object.array('facevertexalphadata') ? 'alpha' : '');

export function getSphere(positions: Float32Array): { center: Vector3; radius: number } {
  const min = [Infinity, Infinity, Infinity];
  const max = [-Infinity, -Infinity, -Infinity];
  for (let i = 0; i < positions.length; i++) {
    const v = positions[i]!;
    // NaN and infinite values are not drawn: they must not change the bounds
    if (!Number.isFinite(v)) continue;
    const k = i % 3;
    if (v < min[k]!) min[k] = v;
    if (v > max[k]!) max[k] = v;
  }
  if (!Number.isFinite(min[0]! + min[1]! + min[2]!)) return { center: new Vector3(), radius: 0 };
  const center = new Vector3().fromArray(min).add(new Vector3().fromArray(max)).multiplyScalar(0.5);
  return { center, radius: center.distanceTo(new Vector3().fromArray(max)) };
}

function getOwnNormals(object: GraphicObject, mesh: Mesh): Float32Array | null {
  const normals = object.props.vertexnormals ? object.array('vertexnormals') : undefined;
  if (!normals || normals.columns !== 3 || 3 * normals.rows !== mesh.positions.length) return null;
  const n = normals.rows;
  const out = new Float32Array(3 * n);
  for (let k = 0; k < 3; k++) for (let i = 0; i < n; i++) out[3 * i + k] = normals.values[k * n + i]!;
  return out;
}

/** RGBA of each vertex, for the edges and for the markers. */
function getRgbaOfVertices(object: GraphicObject, view: AxesView, n: number): Uint8Array | null {
  const data = object.array(object.type === 'surface' ? 'cdata' : 'facevertexcdata');
  if (!data) return null;
  const isRgb = object.type === 'surface' ? data.pages === 3 : data.columns === 3;
  const colors = toRgba(data, isRgb, view.map, view.clim, object.str('cdatamapping') === 'direct');
  const nColors = colors.length / 4;
  const out = new Uint8Array(4 * n);
  for (let i = 0; i < n; i++) for (let k = 0; k < 4; k++) out[4 * i + k] = colors[4 * (nColors === n ? i : 0) + k]!;
  return out;
}

type VertexColors = { isPerFace: boolean; isTransparent: boolean } & ({ name: 'value'; values: Float32Array } | { name: 'rgba'; values: Uint8Array });

/** Opacity between 0 and 1. Null: same value everywhere */
function getOpacity(object: GraphicObject): MatlabArray | null {
  if (typeof object.get('facealpha') === 'number') return null;
  return object.array(object.type === 'surface' ? 'alphadata' : 'facevertexalphadata') ?? null;
}

function getVertexColors(object: GraphicObject, mesh: Mesh, view: AxesView): VertexColors | null {
  const faceColor = object.get('facecolor');
  const isSurface = object.type === 'surface';
  const nVertices = mesh.positions.length / 3;
  const opacity = getOpacity(object);
  const data = Array.isArray(faceColor) ? undefined : object.array(isSurface ? 'cdata' : 'facevertexcdata');
  const isRgb = data !== undefined && (isSurface ? data.pages === 3 : data.columns === 3);
  const nColors = data ? (isRgb ? data.values.length / 3 : data.values.length) : 0;
  // Values of the vertices: the colormap is applied to each pixel
  if (faceColor === 'interp' && data && !isRgb && nColors === nVertices && !opacity) {
    const values = new Float32Array(nVertices);
    const isDirect = object.str('cdatamapping') === 'direct';
    for (let i = 0; i < nVertices; i++) {
      const v = data.values[i]!;
      // Direct: index in the colormap, converted with the limits
      values[i] = Number.isNaN(v) ? NO_VALUE : isDirect ? view.clim[0] + ((v - 0.5) / view.map.size) * (view.clim[1] - view.clim[0]) : v;
    }
    return { name: 'value', values, isPerFace: false, isTransparent: false };
  }
  if (!data && !opacity) return null;
  const colors = data ? toRgba(data, isRgb, view.map, view.clim, object.str('cdatamapping') === 'direct') : null;
  const uniform = Array.isArray(faceColor) ? (faceColor as number[]).map((c) => Math.round(255 * c)) : [128, 128, 128];
  const nOpacity = opacity?.values.length ?? 0;
  const isPerFace = faceColor === 'flat' || (nOpacity > 0 && nOpacity !== nVertices && !isSurface) || object.get('facealpha') === 'flat';
  const n = isPerFace ? mesh.triangles.length : nVertices;
  const values = new Uint8Array(4 * n);
  let isTransparent = false;
  // Colors of the faces, of the vertices, or only one
  const pick = (count: number, vertex: number, face: number) => (count === 1 ? 0 : count === nVertices ? vertex : face);
  const nFaces = isSurface ? nColors : (object.array('faces')?.rows ?? 0);
  for (let i = 0; i < n; i++) {
    const t = Math.floor(i / 3);
    const face = isPerFace ? mesh.faceOf[t]! : 0;
    // Color of a face: the one of its first vertex, if there is one for each vertex
    const first = isPerFace ? mesh.triangles[3 * t]! : i;
    const c = colors ? 4 * (nColors === nFaces && nFaces !== nVertices ? getCell(object, face, data!) : pick(nColors, first, face)) : 0;
    for (let k = 0; k < 3; k++) values[4 * i + k] = colors ? colors[c + k]! : uniform[k]!;
    let a = colors ? colors[c + 3]! / 255 : 1;
    if (opacity) a *= opacity.values[Math.min(nOpacity - 1, pick(nOpacity, isPerFace && object.get('facealpha') === 'interp' ? mesh.triangles[i]! : first, face))]!;
    if (a > 0.004 && a < 0.996) isTransparent = true;
    values[4 * i + 3] = Math.round(255 * Math.max(0, Math.min(1, a)));
  }
  return { name: 'rgba', values, isPerFace, isTransparent };
}

/** Surface with one color for each cell: the table has one row and one column less than the vertices. */
function getCell(object: GraphicObject, face: number, data: MatlabArray): number {
  if (object.type !== 'surface') return face;
  const rows = object.array('zdata')!.rows;
  return Math.min(data.columns - 1, Math.floor(face / rows)) * data.rows + Math.min(data.rows - 1, face % rows);
}

/** Picture of a surface: slices of the MRI. */
function getPicture(object: GraphicObject, view: AxesView): { texture: Texture; isTransparent: boolean } | null {
  const data = object.array('cdata');
  if (!data) return null;
  const { rows, columns } = data;
  const colors = toRgba(data, data.pages === 3, view.map, view.clim, object.str('cdatamapping') === 'direct');
  const opacity = getOpacity(object);
  const n = rows * columns;
  const pixels = new Uint8Array(4 * n);
  let isTransparent = false;
  for (let c = 0; c < columns; c++) {
    for (let r = 0; r < rows; r++) {
      const from = c * rows + r;
      const to = 4 * (r * columns + c);
      let a = colors[4 * from + 3]!;
      if (opacity) a *= Math.max(0, Math.min(1, opacity.values[opacity.values.length === n ? from : 0]!));
      if (a > 1 && a < 254) isTransparent = true;
      for (let k = 0; k < 3; k++) pixels[to + k] = colors[4 * from + k]!;
      pixels[to + 3] = a;
    }
  }
  const texture = new DataTexture(pixels, columns, rows, RGBAFormat);
  texture.wrapS = ClampToEdgeWrapping;
  texture.wrapT = ClampToEdgeWrapping;
  texture.minFilter = LinearFilter;
  texture.magFilter = LinearFilter;
  texture.needsUpdate = true;
  return { texture, isTransparent };
}
