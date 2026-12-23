// This file is part of the Brainstorm software: https://neuroimage.usc.edu/brainstorm
// Copyright (c) University of Southern California & McGill University
// Distributed under the terms of the GNU General Public License (GPLv3), see doc/license.html
// Authors: Takfarinas Medani, 2026

import {
  BufferAttribute, BufferGeometry, Color, DoubleSide, DynamicDrawUsage, LineBasicMaterial, LineSegments, LinearSRGBColorSpace, Matrix3, Mesh,
  OrthographicCamera, Quaternion, Scene, ShaderMaterial, Vector3, WebGLRenderer,
} from 'three';
import type { SurfaceAnswer } from '../api/types';
import type { SurfaceOptions } from '../state/store';

export type ViewName = 'left' | 'right' | 'front' | 'back' | 'top' | 'bottom';

// Position of the camera and vertical axis: same as SetStandardView in figure_3d.m
const VIEWS: Record<ViewName, [[number, number, number], [number, number, number]]> = {
  left: [[0, 1, 0], [0, 0, 1]],
  right: [[0, -1, 0], [0, 0, 1]],
  front: [[1, 0, 0], [0, 0, 1]],
  back: [[-1, 0, 0], [0, 0, 1]],
  top: [[0, 0, 1], [1, 0, 0]],
  bottom: [[0, 0, -1], [1, 0, 0]],
};

// Lights of figure_3d.m: azimuth and elevation, from the first position of the camera
const LIGHTS = [[0, 40], [180, 40], [0, -90], [90, 0], [-90, 0]] as const;

const VERTEX_SHADER = /* glsl */ `
  attribute vec4 vertexColor;
  attribute float hemisphere;
  uniform vec3 structOffset;
  varying vec3 vColor;
  varying vec3 vNormal;
  varying vec3 vPoint;
  varying float vHemisphere;
  void main() {
    vColor = vertexColor.rgb;
    vNormal = normal;
    vHemisphere = hemisphere;
    vPoint = position + structOffset * (hemisphere == 1. ? 1. : hemisphere == 2. ? -1. : 0.);
    gl_Position = projectionMatrix * modelViewMatrix * vec4(vPoint, 1.);
  }
`;

// Same light as a MATLAB patch: ambient 0.5, diffuse 0.5, specular 0.2, exponent 1, light color 0.4
const FRAGMENT_SHADER = /* glsl */ `
  uniform vec3 lights[6];
  uniform vec3 toCamera;
  uniform float opacity;
  uniform vec3 cut;
  uniform vec3 cutSide;
  uniform float hidden;
  varying vec3 vColor;
  varying vec3 vNormal;
  varying vec3 vPoint;
  varying float vHemisphere;
  void main() {
    if (hidden > 0. && abs(vHemisphere - hidden) < .5) discard;
    // A point is visible if at least one of the cuts keeps it
    if (cutSide != vec3(0.)) {
      vec3 isKept = step(vec3(1e-12), cutSide * (cut - vPoint));
      if (isKept.x + isKept.y + isKept.z == 0.) discard;
    }
    vec3 n = normalize(vNormal);
    if (dot(n, toCamera) < 0.) n = -n;
    float diffuse = 0.;
    float specular = 0.;
    for (int i = 0; i < 6; i++) {
      float d = dot(n, lights[i]);
      if (d > 0.) {
        diffuse += .4 * d;
        specular += .4 * max(0., dot(reflect(-lights[i], n), toCamera));
      }
    }
    gl_FragColor = vec4(vColor * (.5 + .5 * diffuse) + .2 * .5 * specular, opacity);
  }
`;

/** Position of the camera, in the coordinates of the subject: it can be copied to another figure. */
export interface CameraView {
  direction: Vector3;
  up: Vector3;
  target: Vector3;
  /** Half of the smallest side of the figure, in meters */
  half: number;
}

/** One surface, drawn with the graphics card. */
export class SurfaceScene {
  private readonly renderer: WebGLRenderer;
  private readonly scene = new Scene();
  private readonly camera = new OrthographicCamera();
  private readonly material: ShaderMaterial;
  private readonly edgeMaterial = new LineBasicMaterial({ transparent: true });
  private readonly geometry = new BufferGeometry();
  private readonly mesh: Mesh;
  private edges: LineSegments | null = null;
  private colors = new BufferAttribute(new Uint8Array(0), 4, true);
  private readonly center = new Vector3();
  private readonly rotation = new Matrix3();
  private size = new Vector3();
  private vertices: Float32Array | null = null;
  // For the cuts, as in UpdateSurfaceAlpha in figure_3d.m
  private readonly mean = new Vector3();
  private readonly max = new Vector3();
  private isHemisphere = false;
  private options: SurfaceOptions | null = null;
  private edgeColor: number[] = [0, 0, 0];
  private radius = 0.1;
  private aspect = 1;
  private zoom = 1;
  private readonly pan = { x: 0, y: 0 };
  private readonly direction = new Vector3(0, 0, 1);
  private readonly up = new Vector3(1, 0, 0);
  private frame = 0;
  isLost = false;

  constructor(canvas: HTMLCanvasElement, viewRotation: number[][] | undefined, private readonly defaultZoom: number) {
    this.renderer = new WebGLRenderer({ canvas, antialias: true, powerPreference: 'high-performance' });
    this.renderer.outputColorSpace = LinearSRGBColorSpace;
    this.renderer.setClearColor(new Color(0, 0, 0));
    this.zoom = defaultZoom;
    if (viewRotation) this.rotation.fromArray(viewRotation.flat()).transpose();
    this.material = new ShaderMaterial({
      vertexShader: VERTEX_SHADER,
      fragmentShader: FRAGMENT_SHADER,
      side: DoubleSide,
      polygonOffset: true,
      polygonOffsetFactor: 1,
      polygonOffsetUnits: 1,
      uniforms: {
        structOffset: { value: new Vector3() },
        lights: { value: Array.from({ length: 6 }, () => new Vector3(0, 0, 1)) },
        toCamera: { value: new Vector3(0, 0, 1) },
        opacity: { value: 1 },
        cut: { value: new Vector3() },
        cutSide: { value: new Vector3() },
        hidden: { value: 0 },
      },
    });
    this.mesh = new Mesh(this.geometry, this.material);
    this.mesh.frustumCulled = false;
    this.scene.add(this.mesh);
    this.setView('top');
    this.setFixedLights();
    canvas.addEventListener('webglcontextlost', () => (this.isLost = true));
    canvas.addEventListener('webglcontextrestored', () => {
      this.isLost = false;
      this.draw();
    });
  }

  // ===== DATA =====
  setSurface(surface: SurfaceAnswer): void {
    this.geometry.setIndex(new BufferAttribute(surface.faces.values, 1));
    this.geometry.setAttribute('hemisphere', new BufferAttribute(surface.hemisphere.values, 1));
    this.isHemisphere = surface.hemisphere.values.some((h) => h > 0);
    // Own copy: the smoothing writes in it, and other figures can display the same surface
    this.geometry.setAttribute('position', new BufferAttribute(new Float32Array(surface.vertices.values.length), 3));
    this.geometry.deleteAttribute('normal');
    this.removeEdges();
    this.colors = new BufferAttribute(new Uint8Array(4 * surface.vertices.columns).fill(255), 4, true);
    this.colors.setUsage(DynamicDrawUsage);
    this.geometry.setAttribute('vertexColor', this.colors);
    this.setVertices(surface.vertices.values);
    // The camera does not move when the surface is smoothed
    this.geometry.computeBoundingBox();
    const box = this.geometry.boundingBox!;
    box.getCenter(this.center);
    box.getSize(this.size);
    this.radius = Math.max(this.size.x, this.size.y, this.size.z) / 2;
    this.draw();
  }

  setVertices(vertices: Float32Array): void {
    if (vertices === this.vertices) return;
    this.vertices = vertices;
    const position = this.geometry.getAttribute('position') as BufferAttribute;
    position.array.set(vertices);
    position.needsUpdate = true;
    this.geometry.computeVertexNormals();
    const mean = [0, 0, 0];
    const max = [0, 0, 0];
    for (let i = 0; i < vertices.length; i++) {
      const v = vertices[i]!;
      const k = i % 3;
      mean[k]! += v;
      if (Math.abs(v) > max[k]!) max[k] = Math.abs(v);
    }
    this.mean.fromArray(mean).divideScalar(Math.max(1, vertices.length / 3));
    this.max.fromArray(max);
    // The cuts depend on the vertices
    if (this.options) this.setOptions(this.options, this.edgeColor);
    this.draw();
  }

  /** RGBA of the vertices: call updateColors() after a change. */
  get colorValues(): Uint8Array {
    return this.colors.array as Uint8Array;
  }

  updateColors(): void {
    this.colors.needsUpdate = true;
    this.draw();
  }

  setOptions(options: SurfaceOptions, edgeColor: number[]): void {
    this.options = options;
    this.edgeColor = edgeColor;
    const { uniforms } = this.material;
    uniforms.opacity!.value = 1 - options.alpha;
    this.material.transparent = options.alpha > 0;
    this.mesh.visible = options.alpha < 1;
    // Same limits as UpdateSurfaceAlpha in figure_3d.m
    const { isHemisphere } = this;
    const resect = [...options.resect];
    if (!isHemisphere && options.hemisphere === 'right') resect[1] = Math.max(1e-7, resect[1]!);
    if (!isHemisphere && options.hemisphere === 'left') resect[1] = Math.min(-1e-7, resect[1]!);
    uniforms.cut!.value.fromArray(resect).multiply(this.max).add(this.mean);
    uniforms.cutSide!.value.fromArray(resect.map(Math.sign));
    uniforms.hidden!.value = !isHemisphere ? 0 : options.hemisphere === 'left' ? 2 : options.hemisphere === 'right' ? 1 : 0;
    uniforms.structOffset!.value.set(0, options.hemisphere === 'struct' ? 0.6 * this.size.y : 0, 0);
    // Edges of the triangles
    const isEdges = options.isEdges && options.hemisphere === 'none' && options.resect.every((r) => r === 0);
    if (isEdges) {
      this.edges ??= this.createEdges();
      this.edgeMaterial.color.setRGB(edgeColor[0]!, edgeColor[1]!, edgeColor[2]!, LinearSRGBColorSpace);
      this.edgeMaterial.opacity = 1 - options.alpha;
    }
    if (this.edges) this.edges.visible = isEdges;
    this.draw();
  }

  /** Created once: they use the same positions as the surface. */
  private createEdges(): LineSegments {
    const faces = this.geometry.getIndex()!.array;
    const lines = new Uint32Array(2 * faces.length);
    for (let i = 0, k = 0; i < faces.length; i += 3) {
      for (let e = 0; e < 3; e++) {
        lines[k++] = faces[i + e]!;
        lines[k++] = faces[i + ((e + 1) % 3)]!;
      }
    }
    const geometry = new BufferGeometry();
    geometry.setAttribute('position', this.geometry.getAttribute('position'));
    geometry.setIndex(new BufferAttribute(lines, 1));
    const edges = new LineSegments(geometry, this.edgeMaterial);
    edges.frustumCulled = false;
    this.scene.add(edges);
    return edges;
  }

  private removeEdges(): void {
    if (!this.edges) return;
    this.scene.remove(this.edges);
    this.edges.geometry.dispose();
    this.edges = null;
  }

  // ===== CAMERA =====
  setView(name: ViewName): void {
    const [direction, up] = VIEWS[name];
    // Row vector * matrix, as in figure_3d.m
    const inverse = this.rotation.clone().transpose();
    this.direction.fromArray(direction).applyMatrix3(inverse).normalize();
    this.up.fromArray(up).applyMatrix3(inverse);
    this.up.addScaledVector(this.direction, -this.up.dot(this.direction)).normalize();
    this.pan.x = 0;
    this.pan.y = 0;
    this.draw();
  }

  private setFixedLights(): void {
    const right = this.up.clone().cross(this.direction);
    LIGHTS.forEach(([azimuth, elevation], i) => {
      const az = (azimuth * Math.PI) / 180;
      const el = (elevation * Math.PI) / 180;
      (this.material.uniforms.lights!.value as Vector3[])[i]!.set(0, 0, 0)
        .addScaledVector(right, Math.cos(el) * Math.sin(az))
        .addScaledVector(this.direction, Math.cos(el) * Math.cos(az))
        .addScaledVector(this.up, Math.sin(el));
    });
  }

  /** Free rotation, in degrees: the surface follows the mouse. */
  rotate(dx: number, dy: number): void {
    const right = this.up.clone().cross(this.direction).normalize();
    const turn = new Quaternion().setFromAxisAngle(this.up, (-dx * Math.PI) / 180)
      .multiply(new Quaternion().setFromAxisAngle(right, (-dy * Math.PI) / 180));
    this.direction.applyQuaternion(turn).normalize();
    this.up.applyQuaternion(turn);
    this.up.addScaledVector(this.direction, -this.up.dot(this.direction)).normalize();
    this.draw();
  }

  roll(angle: number): void {
    this.up.applyAxisAngle(this.direction, (angle * Math.PI) / 180).normalize();
    this.draw();
  }

  /** Moves the surface, in pixels. */
  move(dx: number, dy: number): void {
    const pixel = (this.camera.top - this.camera.bottom) / this.renderer.domElement.clientHeight;
    this.pan.x -= dx * pixel;
    this.pan.y += dy * pixel;
    this.draw();
  }

  zoomBy(factor: number): void {
    this.zoom = Math.max(0.1, Math.min(100, this.zoom * factor));
    this.draw();
  }

  private getTarget(): Vector3 {
    const right = this.up.clone().cross(this.direction);
    return this.center.clone().addScaledVector(right, this.pan.x).addScaledVector(this.up, this.pan.y);
  }

  getCamera(): CameraView {
    return { direction: this.direction.clone(), up: this.up.clone(), target: this.getTarget(), half: this.radius / this.zoom };
  }

  setCamera({ direction, up, target, half }: CameraView): void {
    this.direction.copy(direction);
    this.up.copy(up);
    const move = target.clone().sub(this.center);
    this.pan.x = move.dot(this.up.clone().cross(this.direction));
    this.pan.y = move.dot(this.up);
    this.zoom = this.radius / half;
    this.draw();
  }

  reset(): void {
    this.zoom = this.defaultZoom;
    this.setView('top');
  }

  resize(width: number, height: number): void {
    if (width < 1 || height < 1) return;
    this.renderer.setPixelRatio(Math.min(2, devicePixelRatio));
    this.renderer.setSize(width, height, false);
    this.aspect = width / height;
    this.render();
  }

  // ===== DRAW =====
  /** Draws once before the next refresh of the screen. */
  draw(): void {
    this.frame ||= requestAnimationFrame(() => {
      this.frame = 0;
      this.render();
    });
  }

  render(): void {
    if (this.isLost) return;
    const half = this.radius / this.zoom;
    const width = this.aspect >= 1 ? half * this.aspect : half;
    const height = this.aspect >= 1 ? half : half / this.aspect;
    const distance = 10 * this.radius;
    const { camera } = this;
    Object.assign(camera, { left: -width, right: width, top: height, bottom: -height, near: 0.1 * this.radius, far: 20 * this.radius });
    camera.updateProjectionMatrix();
    const target = this.getTarget();
    camera.position.copy(target).addScaledVector(this.direction, distance);
    camera.up.copy(this.up);
    camera.lookAt(target);
    // The last light moves with the camera
    (this.material.uniforms.lights!.value as Vector3[])[5]!.copy(this.direction);
    this.material.uniforms.toCamera!.value.copy(this.direction);
    this.renderer.render(this.scene, camera);
  }

  dispose(): void {
    cancelAnimationFrame(this.frame);
    this.removeEdges();
    this.geometry.dispose();
    this.material.dispose();
    this.edgeMaterial.dispose();
    this.renderer.dispose();
    this.renderer.forceContextLoss();
  }
}
