// Copied from EasyDraw.jl @ 7cca3ad : src/window/EasyDraw.qml; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
// The drawing window of PFEMDraw's `draw` and `assign` (window.jl): a view of the Julia `Editor`, a frame (the canvas,
// the tabs, the status line) showing one page at a time, each its own QML file (src/pages/<page>/), loaded with this
// window as its `frame`. Everything shown comes from Julia.background()/overlay()/panel() (JSON); every action calls one
// Julia function, then refresh().
import QtQuick
import QtQuick.Controls
import QtQuick.Layouts
import QtQuick.Dialogs
import jlqml

ApplicationWindow {
    id: win
    width: 1400; height: 900; visible: true
    title: panel.title
    property var panel: JSON.parse(Julia.panel())
    property string shown: ""                                // the page's QML file loaded
    // the page shown: loaded when it changes, the old one first removed (its bindings would read the new page's data)
    function refresh() { var p = JSON.parse(Julia.panel()); if (p.qml !== shown) { page.source = ""; shown = "" }
        panel = p; if (shown === "") { shown = p.qml; page.setSource(p.qml, { "frame": win }) }
        canvas.requestPaint(); overlay.requestPaint() }
    function act(f) { f(); refresh() }                       // a Julia call that changes the editor, then the view
    function focusCanvas() { canvas.forceActiveFocus() }
    Component.onCompleted: refresh()
    onClosing: Julia.cancel()

    Rectangle {
        id: root; anchors.fill: parent; color: palette.window
        RowLayout {
            anchors.fill: parent; spacing: 0

            // ---- the drawing area, in two layers: the background (grid, domain, the points to be created) repaints
            // after edits, zoom and resizing; the overlay (zones, what the page adds, the cursor) at every move
            Canvas {
                id: canvas
                Layout.fillWidth: true; Layout.fillHeight: true
                focus: true
                function seg(c, l, color, w) { c.strokeStyle = color; c.lineWidth = w; c.beginPath()
                    for (var i = 0; i < l.length; i++) { c.moveTo(l[i][0], l[i][1]); c.lineTo(l[i][2], l[i][3]) } c.stroke() }
                function path(c, p) { c.beginPath(); for (var i = 0; i < p.length; i++) { i == 0 ? c.moveTo(p[i][0], p[i][1]) : c.lineTo(p[i][0], p[i][1]) } }
                // a zone's outlines as one path (several: parts and holes, by c.fillRule = Qt.OddEvenFill, Polygon's inside rule);
                // clips to inside or outside a zone (outside: the canvas with the zone cut out), and to where zone k applies,
                // outside the later zones that may cover it
                function zone(c, rs) { c.beginPath(); for (var r = 0; r < rs.length; r++) { var p = rs[r]
                    for (var i = 0; i < p.length; i++) { i == 0 ? c.moveTo(p[i][0], p[i][1]) : c.lineTo(p[i][0], p[i][1]) } c.closePath() } }
                function clipInside(c, rs) { zone(c, rs); c.clip() }
                function clipOutside(c, rs) { zone(c, rs); c.rect(-10, -10, width + 20, height + 20); c.clip() }
                function applies(c, zs, k) { for (var i = 0; i < zs[k].later.length; i++) clipOutside(c, zs[zs[k].later[i]].rings) }
                // PFEM: the domain (pixels: x0, z0, x1, z1), kept for the overlay; zones are drawn inside it only (the mesh is)
                property var dom: null
                function clipDomain(c) { if (dom) { c.beginPath(); c.rect(dom[0], dom[3], dom[2] - dom[0], dom[1] - dom[3]); c.clip() } }
                function clipOutDomain(c) { if (dom) { c.beginPath(); c.rect(dom[0], dom[3], dom[2] - dom[0], dom[1] - dom[3])
                    c.rect(-10, -10, width + 20, height + 20); c.clip() } }
                onPaint: {
                    var s = JSON.parse(Julia.background(width, height))
                    var c = getContext("2d")
                    c.reset(); c.fillStyle = "white"; c.fillRect(0, 0, width, height)
                    // the picture to trace over, under everything. Loaded once: at once when Qt has it already (the hidden
                    // Image below loaded it), without imageLoaded then, so it is drawn in this pass; otherwise on imageLoaded
                    if (s.backdrop) { if (!isImageLoaded(s.backdrop.url)) loadImage(s.backdrop.url)
                        if (isImageLoaded(s.backdrop.url)) { var b = s.backdrop.rect; c.globalAlpha = s.backdrop.opacity; c.drawImage(s.backdrop.url, b[0], b[1], b[2], b[3]); c.globalAlpha = 1.0 } }
                    // axes box and ticks
                    c.strokeStyle = "#333"; c.lineWidth = 1; c.strokeRect(s.box[0], s.box[1], s.box[2], s.box[3])
                    c.fillStyle = "#333"; c.font = "11px sans-serif"
                    for (var i = 0; i < s.ticks.x.length; i++) { var t = s.ticks.x[i]; c.fillText(t.label, t.px - 8, s.box[1] + s.box[3] + 14) }
                    for (var j = 0; j < s.ticks.z.length; j++) { var u = s.ticks.z[j]; c.fillText(u.label, s.box[0] - 40, u.py + 4) }
                    c.fillText("x [m]", s.box[0] + s.box[2]/2 - 10, s.box[1] + s.box[3] + 30)
                    c.fillText("z [m]", 4, s.box[1] - 8)
                    c.font = "bold 12px sans-serif"; c.fillText(s.title, s.box[0] + s.box[2]/2 - 150, 18)
                    // grid, domain, sides
                    seg(c, s.sub, "rgba(128,128,128,0.15)", 0.5)
                    seg(c, s.el, "rgba(128,128,128,0.45)", 0.7)
                    c.strokeStyle = "black"; c.lineWidth = 1.5
                    c.strokeRect(s.domain[0], s.domain[3], s.domain[2] - s.domain[0], s.domain[1] - s.domain[3])
                    for (var k = 0; k < s.sides.length; k++) seg(c, [s.sides[k].seg], s.sides[k].color, 4)
                    // the zones' fills, each where it applies (the selected one stronger), then the points to be created over them
                    c.fillRule = Qt.OddEvenFill; dom = s.domain
                    for (var f = 0; f < s.fills.length; f++) { c.save(); clipDomain(c); applies(c, s.fills, f); c.globalAlpha = s.fills[f].selected ? 0.35 : 0.12
                        zone(c, s.fills[f].rings); c.fillStyle = s.fills[f].color; c.fill(); c.restore() }
                    c.globalAlpha = 1.0
                    for (var q = 0; q < s.points.length; q++) { c.fillStyle = s.points[q].color; var xy = s.points[q].xy; c.beginPath()
                        for (var n = 0; n < xy.length; n += 2) { c.moveTo(xy[n] + 2.2, xy[n + 1]); c.arc(xy[n], xy[n + 1], 2.2, 0, 2*Math.PI) }
                        c.fill() }                               // one fill per zone: fast on fine meshes
                    // PFEM: the Mesh page's mesh: the elements' edges, then their vertices (the particles), edge and bubble nodes
                    if (s.mesh) { var M = s.mesh; c.strokeStyle = "rgba(20,20,20,0.75)"; c.lineWidth = 0.8; c.beginPath()
                        for (var a = 0; a < M.edges.length; a += 4) { c.moveTo(M.edges[a], M.edges[a + 1]); c.lineTo(M.edges[a + 2], M.edges[a + 3]) }
                        c.stroke()
                        var dots = [[M.vertices, "#111111", 2.4, 0], [M.edge, "#2f6fde", 1.8, 1], [M.bubble, "#2a9d6f", 1.8, 2]]
                        for (var d = 0; d < dots.length; d++) { var xy = dots[d][0], r = dots[d][2]; c.fillStyle = dots[d][1]; c.beginPath()
                            for (var n2 = 0; n2 < xy.length; n2 += 2) { if (dots[d][3] === 1) c.rect(xy[n2] - r, xy[n2 + 1] - r, 2*r, 2*r)
                                else { c.moveTo(xy[n2] + r, xy[n2 + 1]); c.arc(xy[n2], xy[n2 + 1], r, 0, 2*Math.PI) } }
                            c.fill() }
                        // PFEM: the Boundaries page's nodes: each by its condition (a ring: free or a group; a horizontal or
                        // a vertical bar: x or z held; a square: fixed; a diamond beside it, up and right, one per other
                        // condition), and the pick (last, a larger ring)
                        // each symbol drawn twice, white and wider first, to stand out on the zones' colours
                        for (var g = 0; g < M.marks.length; g++) { var mk = M.marks[g], gx = mk.xy
                            for (var pass = 0; pass < 2; pass++) {
                                var halo = pass === 0, bar = mk.shape === "vbar" || mk.shape === "hbar"
                                c.strokeStyle = halo ? "white" : mk.color; c.fillStyle = c.strokeStyle
                                c.lineWidth = (bar ? 4 : mk.shape === "pick" ? 2.5 : 2) + (halo ? 3 : 0); c.beginPath()
                                for (var n3 = 0; n3 < gx.length; n3 += 2) { var u = gx[n3], v = gx[n3 + 1], hw = halo ? 1.5 : 0
                                    if (mk.shape === "square") c.rect(u - 5 - hw, v - 5 - hw, 10 + 2*hw, 10 + 2*hw)
                                    else if (mk.shape === "vbar") { c.moveTo(u, v - 9); c.lineTo(u, v + 9) }
                                    else if (mk.shape === "hbar") { c.moveTo(u - 9, v); c.lineTo(u + 9, v) }
                                    else if (mk.shape === "diamond") { var du = u + 7*mk.offset, dv = v - 7, s4 = 4 + hw
                                        c.moveTo(du, dv - s4); c.lineTo(du + s4, dv); c.lineTo(du, dv + s4); c.lineTo(du - s4, dv); c.closePath() }
                                    else { var r = mk.shape === "pick" ? 9 : 5; c.moveTo(u + r, v); c.arc(u, v, r, 0, 2*Math.PI) } }
                                if (mk.shape === "square" || mk.shape === "diamond") c.fill(); else c.stroke() } } }
                }
                onImageLoaded: requestPaint()
                onPainted: shots.painted()
                Canvas {
                    id: overlay
                    anchors.fill: parent
                    onPaint: {
                        var s = JSON.parse(Julia.overlay(width, height))
                        var c = getContext("2d")
                        c.reset(); c.fillRule = Qt.OddEvenFill
                        // the zones' outlines and vertices (their fills are on the background). A point belongs to the last zone
                        // containing it, so a zone's outline is solid where it applies and faint dashes where later zones cover it.
                        // The selected one last: a glow and a thick line inside its own area (along its edges and the later zones'
                        // edges that bound it: lines twice as wide, clipped to it), larger vertices outlined in white
                        var zs = s.zones, order = []
                        for (var z = 0; z < zs.length; z++) if (!zs[z].selected) order.push(z)
                        for (var z2 = 0; z2 < zs.length; z2++) if (zs[z2].selected) order.push(z2)
                        for (var o = 0; o < order.length; o++) { var k = order[o], zn = zs[k], sel = zn.selected
                            c.save(); canvas.clipOutDomain(c); c.strokeStyle = zn.color; c.lineWidth = 1; c.setLineDash([3, 4])   // PFEM: outside the domain, faint
                            c.globalAlpha = 0.35; canvas.zone(c, zn.rings); c.stroke(); c.restore(); c.save(); canvas.clipDomain(c)
                            c.strokeStyle = zn.color; c.fillStyle = zn.color; c.lineWidth = 1.5; c.setLineDash([5, 4]); c.globalAlpha = sel ? 0.8 : 0.4
                            for (var i = 0; i < zn.later.length; i++) { c.save(); canvas.clipInside(c, zs[zn.later[i]].rings)
                                canvas.zone(c, zn.rings); c.stroke(); c.restore() }
                            c.setLineDash([]); c.save(); canvas.applies(c, zs, k)
                            if (sel) { canvas.clipInside(c, zn.rings); var bounds = [zn.rings]
                                for (var m = 0; m < zn.later.length; m++) bounds.push(zs[zn.later[m]].rings)
                                for (var b = 0; b < bounds.length; b++) { canvas.zone(c, bounds[b])
                                    c.globalAlpha = 0.3; c.lineWidth = 16; c.stroke(); c.globalAlpha = 1.0; c.lineWidth = 6; c.stroke() } }
                            else { canvas.zone(c, zn.rings); c.globalAlpha = 0.7; c.stroke() }
                            c.restore(); c.restore()
                            var r = sel ? 5 : 3, hs = zn.handles; c.globalAlpha = sel ? 1.0 : 0.6
                            for (var v = 0; v < hs.length; v++) { c.fillRect(hs[v][0] - r, hs[v][1] - r, 2*r, 2*r)
                                if (sel) { c.strokeStyle = "white"; c.lineWidth = 1.5; c.strokeRect(hs[v][0] - r, hs[v][1] - r, 2*r, 2*r) } }
                            c.globalAlpha = 1.0 }
                        if (s.picked) { c.strokeStyle = "#111"; c.lineWidth = 2; c.strokeRect(s.picked[0] - 7, s.picked[1] - 7, 14, 14) }   // its row in the panel
                        // the polygon being drawn, the cursor, the domain handle, the cursor's coordinates
                        if (s.sketch.length > 0) { c.setLineDash([6, 4]); canvas.path(c, s.sketch); c.strokeStyle = "black"; c.lineWidth = 1.5; c.stroke(); c.setLineDash([]) }
                        if (s.cursor) { var cx = s.cursor.xy[0], cy = s.cursor.xy[1], r = s.cursor.r; c.beginPath()
                            if (s.cursor.shape === "square") c.rect(cx - r, cy - r, 2*r, 2*r)
                            else if (s.cursor.shape === "diamond") { c.moveTo(cx, cy - r - 2); c.lineTo(cx + r + 2, cy); c.lineTo(cx, cy + r + 2); c.lineTo(cx - r - 2, cy); c.closePath() }
                            else c.arc(cx, cy, r, 0, 2*Math.PI)
                            c.strokeStyle = s.cursor.color; c.lineWidth = r > 6 ? 2.5 : 2; c.stroke() }
                        if (s.handle) { c.fillStyle = "white"; c.fillRect(s.handle[0] - 7, s.handle[1] - 7, 14, 14)
                            c.strokeStyle = "black"; c.lineWidth = 2; c.strokeRect(s.handle[0] - 7, s.handle[1] - 7, 14, 14) }
                        c.fillStyle = "#333"; c.font = "11px sans-serif"; c.fillText(s.readout, s.box[0] + s.box[2] - 260, s.box[1] + s.box[3] + 30)
                        // calibration points clicked on the picture: a cross and its number
                        c.strokeStyle = "#7a5cc7"; c.fillStyle = "#7a5cc7"; c.lineWidth = 2; c.font = "bold 12px sans-serif"
                        for (var m = 0; m < s.calib.length; m++) { var k = s.calib[m].xy; c.beginPath()
                            c.moveTo(k[0] - 8, k[1]); c.lineTo(k[0] + 8, k[1]); c.moveTo(k[0], k[1] - 8); c.lineTo(k[0], k[1] + 8); c.stroke()
                            c.fillText(s.calib[m].n, k[0] + 6, k[1] - 6) }
                        if (s.calib.length === 2) { c.setLineDash([4, 3]); c.beginPath(); c.moveTo(s.calib[0].xy[0], s.calib[0].xy[1])
                            c.lineTo(s.calib[1].xy[0], s.calib[1].xy[1]); c.stroke(); c.setLineDash([]) }      // the scale bar measured
                    }
                    onPainted: shots.painted()
                }
                MouseArea {
                    anchors.fill: parent; hoverEnabled: true
                    acceptedButtons: Qt.LeftButton | Qt.RightButton | Qt.MiddleButton
                    // a hand while panning, a crosshair while a zone is drawn or a scale bar measured
                    cursorShape: win.panel.panning ? Qt.ClosedHandCursor :
                                 (win.panel.page === "layout" && (win.panel.data.zones.drawing || (win.panel.data.calib !== null && win.panel.data.calib.clicked < 2))) ? Qt.CrossCursor : Qt.ArrowCursor
                    onPressed: (m) => { canvas.forceActiveFocus()
                        win.act(() => Julia.press(m.x, m.y, m.button === Qt.RightButton, m.button === Qt.MiddleButton, width, height)) }
                    // moving and leaving change only the overlay (panning both layers); zooming both; none of them the panel (its checks)
                    onPositionChanged: (m) => { Julia.move(m.x, m.y, width, height); if (win.panel.panning) canvas.requestPaint(); overlay.requestPaint() }
                    onReleased: win.act(() => Julia.release())
                    onExited: { Julia.leave(); overlay.requestPaint() }
                    // a mouse wheel zooms; a trackpad pans with two fingers, zooms with Cmd/Ctrl held or a pinch
                    onWheel: (w) => { Julia.wheel(w.x, w.y, w.angleDelta.y, w.pixelDelta.x, w.pixelDelta.y,
                                                  (w.modifiers & (Qt.ControlModifier | Qt.MetaModifier)) !== 0, width, height)
                                      canvas.requestPaint(); overlay.requestPaint() }
                    PinchHandler { target: null
                        onScaleChanged: (delta) => { Julia.pinch(centroid.position.x, centroid.position.y, delta, canvas.width, canvas.height)
                                                     canvas.requestPaint(); overlay.requestPaint() } }
                }
                // the points shown, and recentring on the domain; on the panel's colour, since a native button is translucent
                // (white on white in dark mode)
                Rectangle { anchors.top: parent.top; anchors.right: parent.right; anchors.margins: 4; radius: 4; color: palette.window
                    width: corner.implicitWidth + 8; height: corner.implicitHeight + 8
                    RowLayout { id: corner; anchors.centerIn: parent
                        CheckBox { text: "points"; checked: win.panel.points; onToggled: win.act(() => Julia.show_points(checked)) }
                        Button { text: "Fit view"; onClicked: { win.act(() => Julia.fit_view()); canvas.forceActiveFocus() } } } }
                Keys.onPressed: (k) => {
                    var names = {}; names[Qt.Key_Return] = "enter"; names[Qt.Key_Enter] = "enter"; names[Qt.Key_Backspace] = "backspace"
                    names[Qt.Key_Escape] = "escape"; names[Qt.Key_Z] = "z"; names[Qt.Key_Y] = "y"
                    if (names[k.key] === undefined) return
                    Julia.key(names[k.key], (k.modifiers & (Qt.ControlModifier | Qt.MetaModifier)) !== 0, (k.modifiers & Qt.ShiftModifier) !== 0)
                    win.refresh(); k.accepted = true
                }
            }

            // ---- the side panel: the tabs, Start from a file…, the status line, the page
            ColumnLayout {
                Layout.preferredWidth: 380; Layout.maximumWidth: 380; Layout.fillHeight: true; Layout.margins: 8
                TabBar {
                    id: tabs; Layout.fillWidth: true
                    currentIndex: win.panel.tab                              // the window's pages
                    onCurrentIndexChanged: if (currentIndex !== win.panel.tab) win.act(() => Julia.set_page(currentIndex))
                    Repeater { model: win.panel.tabs; TabButton { text: modelData; width: implicitWidth; leftPadding: 6; rightPadding: 6 } }   // PFEM: sized to their labels (six pages)
                }
                Button { text: "Start from a file…"; onClicked: loadDialog.open()                 // what the window edits, replaced
                    visible: win.panel.tab === 0                                 // PFEM: on the first page only
                    ToolTip.visible: hovered; ToolTip.text: "open a file and start from what it holds" }
                Label { text: win.panel.status; wrapMode: Text.WordWrap; Layout.fillWidth: true }
                Loader { id: page; Layout.fillWidth: true; Layout.fillHeight: true }
            }
        }
    }

    FileDialog { id: loadDialog; fileMode: FileDialog.OpenFile; nameFilters: ["TOML files (*.toml)"]; currentFolder: startdir
        onAccepted: win.act(() => Julia.load(selectedFile.toString())) }

    // screenshots for tests and docs: save each listed page as a PNG, then close
    QtObject {
        id: shots
        property int i: 0
        property int waiting: 0                                  // layers still to paint before the grab
        function next() { if (i >= shotnames.length) { Qt.quit(); return }
            Julia.set_page(shottabs[i]); waiting = 2; win.refresh() }
        function painted() { if (waiting > 0 && --waiting === 0) settle.start() }   // PFEM: then a pause, for a page's own canvas
        function grabNext() { root.grabToImage(function(r) { r.saveToFile(shotdir + "/" + shotnames[shots.i] + ".png"); shots.i++; shots.next() }) }
    }
    Timer { interval: 400; running: shotnames.length > 0; onTriggered: shots.next() }
    Timer { id: settle; interval: 300; onTriggered: shots.grabNext() }      // PFEM: a page's canvas paints a pass later
}
