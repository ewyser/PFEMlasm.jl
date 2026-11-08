// PFEM: new in PFEMDraw (not in EasyDraw). The Mesh page (mesh.jl): the element, picked and drawn on its reference
// triangle (nodes, quadrature points, pressure points), and the mesh's numbers; the mesh itself is on the canvas. Its
// data is `frame.panel.data` (page_json); it calls its own Julia function (page_calls).
import QtQuick
import QtQuick.Controls
import QtQuick.Layouts
import jlqml

Item {
    id: page
    required property var frame
    property var d: frame.panel.data
    property color ink: frame.palette.text                  // the window's text colour (dark mode too)
    onDChanged: diagram.requestPaint()
    ScrollView { anchors.fill: parent; contentWidth: availableWidth; clip: true
    ColumnLayout { width: parent.width
        Label { text: "Element"; font.bold: true }
        ComboBox { model: page.d.choices; currentIndex: page.d.index; visible: page.d.choices.length > 0; Layout.fillWidth: true
            onActivated: (i) => page.frame.act(() => Julia.set_element(i)) }
        Label { text: "The catalog has no option mesh.element."; visible: page.d.choices.length === 0; opacity: 0.6 }
        Label { text: page.d.error; color: "firebrick"; visible: page.d.error !== ""; wrapMode: Text.WordWrap; Layout.fillWidth: true }
        // the element on its reference triangle: corner, edge and bubble nodes (numbered), quadrature points, pressure points
        Canvas { id: diagram; contextType: "2d"; Layout.fillWidth: true; Layout.preferredHeight: 290; visible: page.d.element !== null
            onWidthChanged: requestPaint(); onAvailableChanged: requestPaint()   // ready only after a render pass
            onPaint: {
                var c = getContext("2d"); c.reset()
                var el = page.d.element; if (!el) return
                var m = 34, S = Math.min(width - 2*m, height - 2*m)
                function X(p) { return m + p[0]*S } function Y(p) { return height - m - p[1]*S }
                c.fillStyle = "rgba(47,111,222,0.07)"; c.strokeStyle = page.ink; c.lineWidth = 1.5; c.beginPath()
                c.moveTo(X([0, 0]), Y([0, 0])); c.lineTo(X([1, 0]), Y([1, 0])); c.lineTo(X([0, 1]), Y([0, 1])); c.closePath(); c.fill(); c.stroke()
                for (var p = 0; p < el.pressure.length; p++) { var q = el.pressure[p]
                    c.strokeStyle = "#e0782b"; c.lineWidth = 2; c.beginPath(); c.arc(X(q), Y(q), 7, 0, 2*Math.PI); c.stroke() }
                c.strokeStyle = "#c43c6a"; c.lineWidth = 2
                for (var g = 0; g < el.points.length; g++) { var x = X(el.points[g]), y = Y(el.points[g]); c.beginPath()
                    c.moveTo(x - 5, y - 5); c.lineTo(x + 5, y + 5); c.moveTo(x - 5, y + 5); c.lineTo(x + 5, y - 5); c.stroke() }
                c.font = "bold 12px sans-serif"
                for (var n = 0; n < el.nodes.length; n++) { var nd = el.nodes[n], u = X(nd), v = Y(nd); c.beginPath()
                    if (nd[2] === "corner") { c.fillStyle = page.ink; c.arc(u, v, 6, 0, 2*Math.PI) }
                    else if (nd[2] === "edge") { c.fillStyle = "#2f6fde"; c.rect(u - 5, v - 5, 10, 10) }
                    else { c.fillStyle = "#2a9d6f"; c.moveTo(u, v - 7); c.lineTo(u + 7, v); c.lineTo(u, v + 7); c.lineTo(u - 7, v); c.closePath() }
                    c.fill(); c.fillStyle = page.ink; c.fillText(n + 1, u + 8, v - 8) }
            } }
        Label { textFormat: Text.RichText; wrapMode: Text.WordWrap; Layout.fillWidth: true; visible: page.d.element !== null
            text: "<b>●</b> corner node &nbsp; <font color='#2f6fde'>■</font> edge node &nbsp; <font color='#2a9d6f'>◆</font> bubble node<br>" +
                  "<font color='#c43c6a'>✕</font> quadrature point &nbsp; <font color='#e0782b'>○</font> pressure (per element)" }
        Label { text: page.d.element ? page.d.element.label : ""; font.bold: true; Layout.topMargin: 4 }
        Label { text: page.d.element ? page.d.element.text.join("\n") : ""; wrapMode: Text.WordWrap; Layout.fillWidth: true }
        Label { text: "Mesh"; font.bold: true; Layout.topMargin: 8 }
        Label { text: page.d.info; wrapMode: Text.WordWrap; Layout.fillWidth: true }
        Label { text: "The mesh's vertices are the particles; the canvas shows the elements, their edge and bubble nodes."
            opacity: 0.6; wrapMode: Text.WordWrap; Layout.fillWidth: true; Layout.topMargin: 6 }
    } }
}
