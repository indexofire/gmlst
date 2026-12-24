/**
 * Viewport pan/zoom/touch/CTM/LOD and node pan-focus methods for VisualApp.
 */

import { selectVisibleLabels } from "./visualLayout.js";
import {
  beginPanGesture,
  beginPinchGesture,
  endGesture,
} from "./visualState.js";

export const mstViewportMethods = {
  _setInteracting(active) {
    const next = Boolean(active);
    if (this._isInteracting === next) return;
    this._isInteracting = next;
    const canvas = this.$refs.canvas;
    if (canvas) {
      canvas.classList.toggle("is-interacting", next);
    }
  },
  _writeTransformImmediate(tx, ty, scale) {
    if (!this.graphGroup) return;
    this.graphGroup.setAttribute(
      "transform",
      `translate(${tx} ${ty}) scale(${scale})`,
    );
    const readout = this.$refs.zoomReadout;
    if (readout) {
      readout.textContent = `${Math.round((Number(scale) || 1) * 100)}%`;
    }
  },
  applyViewTransform() {
    const svg = this.$refs.svg;
    this._cam = {
      scale: Number(this.view.scale) || 1,
      tx: Number(this.view.tx) || 0,
      ty: Number(this.view.ty) || 0,
    };
    if (!this.graphGroup) {
      if (svg) {
        this._drawScaleBar(svg);
      }
      return;
    }
    this._writeTransformImmediate(this._cam.tx, this._cam.ty, this._cam.scale);
    if (svg) {
      this._drawScaleBar(svg);
    }
    this._scheduleSemanticZoomLOD();
  },
  _scheduleSemanticZoomLOD() {
    if (this._lodRaf) return;
    this._lodRaf = requestAnimationFrame(() => {
      this._lodRaf = null;
      this._applySemanticZoomLOD();
    });
  },
  _applySemanticZoomLOD() {
    const svg = this.$refs.svg;
    if (!svg || !this.graphGroup) return;
    const scale = Number(this._cam?.scale || this.view.scale) || 1;

    if (this._labelLodItems?.length && this._labelDomEntries?.length) {
      const visibleIds = selectVisibleLabels(
        this._labelLodItems,
        this._labelLodCircles || [],
        scale,
        this.showNodeLabels ? this.labelMode : "off",
      );
      for (let i = 0; i < this._labelDomEntries.length; i += 1) {
        const entry = this._labelDomEntries[i];
        const show = visibleIds.has(entry.idKey);
        if (entry.visible !== show) {
          entry.visible = show;
          entry.el.style.display = show ? "" : "none";
        }
      }
    }

    if (this.showEdgeLabels && this._edgeLabelDomEntries?.length) {
      for (let i = 0; i < this._edgeLabelDomEntries.length; i += 1) {
        const entry = this._edgeLabelDomEntries[i];
        const show = entry.forceShow || entry.gapPx * scale >= 18;
        if (entry.visible !== show) {
          entry.visible = show;
          entry.el.style.display = show ? "" : "none";
        }
      }
    }
  },
  eventClientPoint(event) {
    const nativeEvent = event?.sourceEvent || event;
    if (nativeEvent?.touches?.length) {
      return {
        x: nativeEvent.touches[0].clientX,
        y: nativeEvent.touches[0].clientY,
      };
    }
    if (nativeEvent?.changedTouches?.length) {
      return {
        x: nativeEvent.changedTouches[0].clientX,
        y: nativeEvent.changedTouches[0].clientY,
      };
    }
    if (
      typeof nativeEvent?.clientX !== "number" ||
      typeof nativeEvent?.clientY !== "number"
    ) {
      return null;
    }
    return {
      x: nativeEvent.clientX,
      y: nativeEvent.clientY,
    };
  },
  clientPointToSvg(point, useCachedCtm = false) {
    const svg = this.$refs.svg;
    if (!svg) {
      return null;
    }
    let invMatrix = null;
    const now = performance.now();
    if (useCachedCtm && this._cachedInvCtm && now - this._cachedInvCtmAt < 250) {
      invMatrix = this._cachedInvCtm;
    } else {
      const matrix = svg.getScreenCTM();
      if (!matrix) {
        return null;
      }
      invMatrix = matrix.inverse();
      this._cachedInvCtm = invMatrix;
      this._cachedInvCtmAt = now;
    }
    const svgPoint = svg.createSVGPoint();
    svgPoint.x = point.x;
    svgPoint.y = point.y;
    return svgPoint.matrixTransform(invMatrix);
  },
  clientPointToGraph(point) {
    const svgPoint = this.clientPointToSvg(point, true);
    if (!svgPoint) {
      return null;
    }
    const tx = this._cam?.tx ?? this.view.tx;
    const ty = this._cam?.ty ?? this.view.ty;
    const scale = this._cam?.scale ?? this.view.scale;
    return {
      x: (svgPoint.x - tx) / scale,
      y: (svgPoint.y - ty) / scale,
    };
  },
  fitView() {
    const svg = this.$refs.svg;
    if (!svg) {
      return;
    }
    if (!this.graphGroup) {
      this._fitScale = 1;
      this.view.scale = 1;
      this.view.tx = 0;
      this.view.ty = 0;
      this.applyViewTransform();
      return;
    }
    // Use the drawn node bounds instead of graphGroup.getBBox(): measuring
    // a 600-node MST with hundreds of text labels takes ~6s in Chromium.
    const bounds = this._graphBounds;
    const labelPad = this.showNodeLabels && this.labelMode !== "off"
      ? Math.min(110, Math.max(24, Number(this._graphLabelWidth) || 0))
      : 16;
    const leftPad = this.layoutMode === "tree" ? 36 : labelPad;
    const rightPad = labelPad;
    const topPad = this.layoutMode === "tree" ? 28 : 42;
    const bottomPad = this.layoutMode === "tree" ? 28 : 42;
    const bbox = bounds
      ? {
          x: bounds.minX - leftPad,
          y: bounds.minY - topPad,
          width: bounds.maxX - bounds.minX + leftPad + rightPad,
          height: bounds.maxY - bounds.minY + topPad + bottomPad,
        }
      : this.graphGroup.getBBox();
    if (!bbox.width || !bbox.height) {
      this._fitScale = 1;
      this.view.scale = 1;
      this.view.tx = 0;
      this.view.ty = 0;
      this.applyViewTransform();
      return;
    }
    const vb = svg.viewBox.baseVal;
    const svgW = vb.width || 1400;
    const svgH = vb.height || 900;
    const paddingX = 56;
    const paddingTop = 64;
    const paddingBottom = 56;
    const scaleX = (svgW - 2 * paddingX) / bbox.width;
    const scaleY = (svgH - paddingTop - paddingBottom) / bbox.height;
    const scale = Math.min(scaleX, scaleY, 2.2);
    const cx = bbox.x + bbox.width / 2;
    const cy = bbox.y + bbox.height / 2;
    this._fitScale = scale;
    this.view.scale = scale;
    this.view.tx = svgW / 2 - cx * scale;
    this.view.ty = (svgH + paddingTop - paddingBottom) / 2 - cy * scale;
    this.applyViewTransform();
  },
  panToGraphNode(node) {
    if (!node) {
      return false;
    }
    let nx = Number(node.x);
    let ny = Number(node.y);
    if (!Number.isFinite(nx) || !Number.isFinite(ny)) {
      const rendered = this.currentRenderedGraph?.nodes?.find(
        (candidate) => candidate.id === node.id,
      );
      if (rendered && Number.isFinite(Number(rendered.x)) && Number.isFinite(Number(rendered.y))) {
        nx = Number(rendered.x);
        ny = Number(rendered.y);
      } else {
        const pt = this._getNodePosition(node.id);
        if (Array.isArray(pt) && pt.length >= 2) {
          nx = Number(pt[0]);
          ny = Number(pt[1]);
        }
      }
    }
    if (!Number.isFinite(nx) || !Number.isFinite(ny)) {
      return false;
    }
    const vb = this.$refs.svg?.viewBox?.baseVal;
    const cx = (vb?.width || 1400) / 2;
    const cy = (vb?.height || 900) / 2;
    const scale = Math.max(Number(this.view.scale) || 1, 1);
    this.view.scale = scale;
    this.view.tx = cx - nx * scale;
    this.view.ty = cy - ny * scale;
    this.applyViewTransform();
    this.selectGraphNode(node);
    return true;
  },
  _getCachedCanvasRect() {
    const now = performance.now();
    if (this._cachedCanvasRect && now - this._cachedCanvasRectAt < 250) {
      return this._cachedCanvasRect;
    }
    const canvas = this.$refs.canvas;
    const rect = canvas ? canvas.getBoundingClientRect() : null;
    this._cachedCanvasRect = rect;
    this._cachedCanvasRectAt = now;
    return rect;
  },
  _scheduleZoomSettle() {
    if (this._zoomSettleTimer) {
      clearTimeout(this._zoomSettleTimer);
    }
    this._zoomSettleTimer = setTimeout(() => {
      this._zoomSettleTimer = null;
      if (!this.dragging) {
        this._setInteracting(false);
      }
      this.view.scale = this._cam.scale;
      this.view.tx = this._cam.tx;
      this.view.ty = this._cam.ty;
      const svg = this.$refs.svg;
      if (svg) {
        this._drawScaleBar(svg);
      }
      this._applySemanticZoomLOD();
    }, 120);
  },
  _minZoomScale() {
    const fitScale = Number(this._fitScale);
    const floor = Number.isFinite(fitScale) && fitScale > 0
      ? Math.min(0.02, fitScale * 0.5)
      : 0.02;
    return Math.max(0.001, floor);
  },
  handleWheel(event) {
    event.preventDefault();
    if (!this.graphGroup) {
      return;
    }
    if (this.tooltip.visible) {
      this.tooltip.visible = false;
    }
    this._setInteracting(true);
    const point = this.eventClientPoint(event);
    const svgPoint = point ? this.clientPointToSvg(point, true) : null;
    const multiplier = event.deltaY < 0 ? 1.12 : 0.89;
    const oldScale = this._cam.scale || this.view.scale || 1;
    const minScale = Math.min(this._minZoomScale(), oldScale);
    const newScale = Math.min(8, Math.max(minScale, oldScale * multiplier));
    if (svgPoint && newScale !== oldScale) {
      const scaleRatio = newScale / oldScale;
      this._cam.tx = svgPoint.x - (svgPoint.x - this._cam.tx) * scaleRatio;
      this._cam.ty = svgPoint.y - (svgPoint.y - this._cam.ty) * scaleRatio;
    }
    this._cam.scale = newScale;
    if (!this._zoomRaf) {
      this._zoomRaf = requestAnimationFrame(() => {
        this._zoomRaf = null;
        this._writeTransformImmediate(this._cam.tx, this._cam.ty, this._cam.scale);
      });
    }
    this._scheduleZoomSettle();
  },
  zoomIn() {
    if (!this.graphGroup) return;
    const oldScale = this._cam.scale || this.view.scale || 1;
    const newScale = Math.min(8, oldScale * 1.25);
    if (newScale === oldScale) return;
    const cx = 700, cy = 450;
    const ratio = newScale / oldScale;
    this.view.tx = cx - (cx - this._cam.tx) * ratio;
    this.view.ty = cy - (cy - this._cam.ty) * ratio;
    this.view.scale = newScale;
    this.applyViewTransform();
  },
  zoomOut() {
    if (!this.graphGroup) return;
    const oldScale = this._cam.scale || this.view.scale || 1;
    const minScale = Math.min(this._minZoomScale(), oldScale);
    const newScale = Math.max(minScale, oldScale * 0.8);
    if (newScale === oldScale) return;
    const cx = 700, cy = 450;
    const ratio = newScale / oldScale;
    this.view.tx = cx - (cx - this._cam.tx) * ratio;
    this.view.ty = cy - (cy - this._cam.ty) * ratio;
    this.view.scale = newScale;
    this.applyViewTransform();
  },
  onMouseDown(event) {
    const point = this.eventClientPoint(event);
    // Refresh inverse CTM once at gesture start so mousemove never flushes layout.
    const svgPoint = point ? this.clientPointToSvg(point, false) : null;
    if (!svgPoint) {
      return;
    }
    const start = {
      x: svgPoint.x,
      y: svgPoint.y,
      tx: this._cam.tx,
      ty: this._cam.ty,
    };
    this._gesture = beginPanGesture(start);
    this.dragging = true;
    this.dragStart = start;
    this.$refs.canvas?.classList.add("dragging");
    this._setInteracting(true);
    if (this.tooltip.visible) {
      this.tooltip.visible = false;
    }
  },
  onMouseMove(event) {
    if (this._gesture?.kind !== "pan" || !this.dragStart) {
      return;
    }
    const point = this.eventClientPoint(event);
    const svgPoint = point ? this.clientPointToSvg(point, true) : null;
    if (!svgPoint) {
      return;
    }
    this._cam.tx = this.dragStart.tx + (svgPoint.x - this.dragStart.x);
    this._cam.ty = this.dragStart.ty + (svgPoint.y - this.dragStart.y);
    if (!this._dragRaf) {
      this._dragRaf = requestAnimationFrame(() => {
        this._dragRaf = null;
        // Pure SVG transform mutation: zero Vue reactivity, zero scale-bar
        // DOM churn, and zero LOD recalculation during pan!
        this._writeTransformImmediate(this._cam.tx, this._cam.ty, this._cam.scale);
      });
    }
  },
  onMouseUp() {
    if (this._gesture?.kind !== "pan" && !this.dragging) {
      return;
    }
    this._gesture = endGesture();
    this.dragging = false;
    this.dragStart = null;
    if (this._dragRaf) {
      cancelAnimationFrame(this._dragRaf);
      this._dragRaf = null;
    }
    this._writeTransformImmediate(this._cam.tx, this._cam.ty, this._cam.scale);
    this.view.tx = this._cam.tx;
    this.view.ty = this._cam.ty;
    const canvas = this.$refs.canvas;
    if (canvas) {
      canvas.classList.remove("dragging");
    }
    if (!this._zoomSettleTimer) {
      this._setInteracting(false);
    }
  },
  onTouchStart(event) {
    if (!this.graphGroup) return;
    if (event.touches.length === 1) {
      event.preventDefault();
      const point = this.eventClientPoint(event);
      const svgPoint = point ? this.clientPointToSvg(point, false) : null;
      if (!svgPoint) return;
      const start = { x: svgPoint.x, y: svgPoint.y, tx: this._cam.tx, ty: this._cam.ty };
      this._gesture = beginPanGesture(start);
      this.dragging = true;
      this.dragStart = start;
      this.$refs.canvas?.classList.add("dragging");
      this._setInteracting(true);
      if (this.tooltip.visible) {
        this.tooltip.visible = false;
      }
    } else if (event.touches.length === 2) {
      event.preventDefault();
      if (this._dragRaf) {
        cancelAnimationFrame(this._dragRaf);
        this._dragRaf = null;
      }
      this.dragging = false;
      this.dragStart = null;
      this._setInteracting(true);
      const t0 = event.touches[0], t1 = event.touches[1];
      this._gesture = beginPinchGesture({
        dist: Math.hypot(t1.clientX - t0.clientX, t1.clientY - t0.clientY),
        scale: this._cam.scale,
        tx: this._cam.tx,
        ty: this._cam.ty,
        cx: (t0.clientX + t1.clientX) / 2,
        cy: (t0.clientY + t1.clientY) / 2,
      });
    }
  },
  onTouchMove(event) {
    if (event.touches.length === 1 && this._gesture?.kind === "pan" && this.dragStart) {
      event.preventDefault();
      const point = this.eventClientPoint(event);
      const svgPoint = point ? this.clientPointToSvg(point, true) : null;
      if (!svgPoint) return;
      this._cam.tx = this.dragStart.tx + (svgPoint.x - this.dragStart.x);
      this._cam.ty = this.dragStart.ty + (svgPoint.y - this.dragStart.y);
      if (!this._dragRaf) {
        this._dragRaf = requestAnimationFrame(() => {
          this._dragRaf = null;
          this._writeTransformImmediate(this._cam.tx, this._cam.ty, this._cam.scale);
        });
      }
    } else if (event.touches.length === 2 && this._gesture?.kind === "pinch") {
      event.preventDefault();
      const pinch = this._gesture.start;
      const t0 = event.touches[0], t1 = event.touches[1];
      const dist = Math.hypot(t1.clientX - t0.clientX, t1.clientY - t0.clientY);
      const ratio = dist / (pinch.dist || 1);
      const baseScale = pinch.scale || 1;
      const minScale = Math.min(this._minZoomScale(), baseScale);
      const newScale = Math.min(8, Math.max(minScale, baseScale * ratio));
      const svgPoint = this.clientPointToSvg({ x: pinch.cx, y: pinch.cy }, true);
      if (svgPoint) {
        const scaleRatio = newScale / baseScale;
        this._cam.tx = svgPoint.x - (svgPoint.x - pinch.tx) * scaleRatio;
        this._cam.ty = svgPoint.y - (svgPoint.y - pinch.ty) * scaleRatio;
      }
      this._cam.scale = newScale;
      if (!this._zoomRaf) {
        this._zoomRaf = requestAnimationFrame(() => {
          this._zoomRaf = null;
          this._writeTransformImmediate(this._cam.tx, this._cam.ty, this._cam.scale);
        });
      }
      this._scheduleZoomSettle();
    }
  },
  onTouchEnd(event) {
    if (event.touches.length < 2 && this._gesture?.kind === "pinch") {
      this._gesture = endGesture();
    }
    if (event.touches.length === 0) {
      const wasActive = this._gesture?.kind !== "idle" || this.dragging;
      this._gesture = endGesture();
      this.dragging = false;
      this.dragStart = null;
      if (this._dragRaf) {
        cancelAnimationFrame(this._dragRaf);
        this._dragRaf = null;
      }
      if (wasActive) {
        this._writeTransformImmediate(this._cam.tx, this._cam.ty, this._cam.scale);
        this.view.tx = this._cam.tx;
        this.view.ty = this._cam.ty;
        this.view.scale = this._cam.scale;
      }
      this.$refs.canvas?.classList.remove("dragging");
      if (!this._zoomSettleTimer) {
        this._setInteracting(false);
      }
    }
  },
};
