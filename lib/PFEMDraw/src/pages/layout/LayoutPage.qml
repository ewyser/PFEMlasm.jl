// Copied from EasyDraw.jl @ 7cca3ad : src/pages/layout/LayoutPage.qml; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
// The Layout page (layout.jl): the domain (sized by hand, or following a picture) and the zones drawn on it. Its data is
// `frame.panel.data` (page_json); it calls its own Julia functions (page_calls) and the frame's (undo, redo, select_zone).
import QtQuick
import QtQuick.Controls
import QtQuick.Layouts
import QtQuick.Dialogs
import jlqml

Item {
    id: page
    required property var frame
    property var d: frame.panel.data
    ScrollView { anchors.fill: parent; contentWidth: availableWidth; clip: true
    ColumnLayout { width: parent.width
        Label { text: page.d.picture && page.d.backdrop ? "Domain, fitted to the picture" : "Domain"; font.bold: true }
        GridLayout { Layout.fillWidth: true; columns: 2; columnSpacing: 8
            RowLayout { Layout.columnSpan: 2; Layout.topMargin: 6
                RadioButton { text: "Domain"; checked: !page.d.picture; onClicked: page.frame.act(() => Julia.use_picture(false)) }
                RadioButton { text: "Picture to draw on"; checked: page.d.picture
                    onClicked: { page.frame.act(() => Julia.use_picture(true)); if (page.d.backdrop === null) imageDialog.open() } } }
            // the picture: choose it, give its scale (a scale bar measured on it, or its width), place it
            GroupBox { id: pic; visible: page.d.picture; Layout.columnSpan: 2; Layout.fillWidth: true
                property var b: page.d.backdrop
                property bool measured: page.d.calib !== null && page.d.calib.clicked === 2
                ColumnLayout { anchors.fill: parent
                    RowLayout { Layout.fillWidth: true
                        Label { text: pic.b ? pic.b.name : "no picture chosen"; elide: Text.ElideMiddle; Layout.fillWidth: true }
                        Button { text: pic.b ? "Replace…" : "Choose…"; highlighted: !pic.b; onClicked: imageDialog.open() }
                        Button { text: "Remove"; visible: pic.b !== null; onClicked: page.frame.act(() => Julia.remove_backdrop()) } }
                    GridLayout { visible: pic.b !== null; columns: 2; columnSpacing: 8; Layout.fillWidth: true
                        Button { text: "Measure a scale bar"; highlighted: page.d.calib !== null; Layout.columnSpan: 2
                            onClicked: { page.frame.act(() => Julia.scale_bar()); page.frame.focusCanvas() } }
                        Label { visible: pic.measured; text: pic.measured ? "its length [m]\n(" + page.d.calib.shown + " m as shown)" : "" }
                        TextField { visible: pic.measured; placeholderText: "type it, then Enter"; Layout.fillWidth: true
                            onEditingFinished: page.frame.act(() => Julia.apply_scale(text)) }
                        Label { text: "or its width [m]" }
                        TextField { text: pic.b ? pic.b.width : ""; Layout.fillWidth: true; onEditingFinished: page.frame.act(() => Julia.set_backdrop_field("width", text)) }
                        Label { text: "lower-left x [m]" }
                        TextField { text: pic.b ? pic.b.x0 : ""; Layout.fillWidth: true; onEditingFinished: page.frame.act(() => Julia.set_backdrop_field("x0", text)) }
                        Label { text: "lower-left z [m]" }
                        TextField { text: pic.b ? pic.b.z0 : ""; Layout.fillWidth: true; onEditingFinished: page.frame.act(() => Julia.set_backdrop_field("z0", text)) }
                        Label { text: "opacity" }
                        Slider { from: 0; to: 1; value: pic.b ? pic.b.opacity : 0.6; Layout.fillWidth: true
                            onMoved: page.frame.act(() => Julia.set_backdrop_field("opacity", value.toFixed(2))) } }
                    Label { Layout.fillWidth: true; wrapMode: Text.WordWrap; opacity: 0.6
                        text: "Measure a scale bar: click its two ends on the picture, then type its length. Or type the picture's width. The domain follows the picture, from the origin to its far corner (a negative lower-left corner crops it). Then draw the zones on it." } } }
            Label { text: "Lx [m]"; Layout.topMargin: 6 } TextField { text: page.d.domain.Lx; Layout.fillWidth: true; onEditingFinished: page.frame.act(() => Julia.set_field("Lx", text)) }
            Label { text: "Lz [m]" } TextField { text: page.d.domain.Lz; Layout.fillWidth: true; onEditingFinished: page.frame.act(() => Julia.set_field("Lz", text)) }
            Label { text: "cell size h [m]" } TextField { text: page.d.domain.h; Layout.fillWidth: true; onEditingFinished: page.frame.act(() => Julia.set_field("h", text)) }
            Label { text: "width y [m], 3D" } TextField { text: page.d.domain.width; placeholderText: "none: 2D"; Layout.fillWidth: true
                onEditingFinished: page.frame.act(() => Julia.set_field("width", text)) }
            Label { text: page.d.domain.nel; Layout.columnSpan: 2 }
            Label { text: "points per cell" } ComboBox { model: page.d.domain.nis; currentIndex: page.d.domain.ni; Layout.fillWidth: true
                onActivated: (i) => page.frame.act(() => Julia.set_ni(i)) }
        }
        GridLayout { Layout.fillWidth: true; columns: 3; columnSpacing: 8; Layout.topMargin: 8
            Label { text: "Zones"; font.bold: true; Layout.columnSpan: 3 }
            RowLayout { Layout.columnSpan: 3; Layout.fillWidth: true
                Rectangle { width: 16; height: 16; radius: 3; color: page.d.zones.color; visible: page.d.zones.color !== "" }   // its colour on the canvas
                ComboBox { model: page.d.zones.names; currentIndex: page.d.zones.selected; Layout.fillWidth: true
                    onActivated: (i) => page.frame.act(() => Julia.select_zone(i)) } }
            Label { text: "name" } TextField { text: page.d.zones.name; Layout.columnSpan: 2; Layout.fillWidth: true
                onEditingFinished: page.frame.act(() => Julia.rename_zone(text)) }
            Label { text: "circle [m]"; font.bold: true; Layout.columnSpan: 3; Layout.topMargin: 6; visible: page.d.zones.circle !== null }
            RowLayout { Layout.columnSpan: 3; visible: page.d.zones.circle !== null   // a Ball zone: centre and radius
                Repeater { model: ["x", "z", "r"]
                    delegate: RowLayout { Label { text: modelData }
                        TextField { text: page.d.zones.circle ? page.d.zones.circle[modelData] : ""; Layout.preferredWidth: 80
                            onEditingFinished: page.frame.act(() => Julia.set_circle(modelData, text)) } } } }
            Label { text: "vertex [m]"; font.bold: true; Layout.columnSpan: 3; Layout.topMargin: 6; visible: page.d.zones.vertex !== null }
            RowLayout { Layout.columnSpan: 3; visible: page.d.zones.vertex !== null   // the vertex last clicked or dragged
                Repeater { model: ["x", "z"]
                    delegate: RowLayout { Label { text: modelData }
                        TextField { text: page.d.zones.vertex ? page.d.zones.vertex[modelData] : ""; Layout.preferredWidth: 95
                            onEditingFinished: page.frame.act(() => Julia.set_picked(modelData, text)) } } }
                Button { text: "×"; implicitWidth: 28; onClicked: page.frame.act(() => Julia.remove_picked())
                    ToolTip.visible: hovered; ToolTip.text: "delete this vertex" } }
            RowLayout { Layout.columnSpan: 3
                Button { id: newZone; text: "+ New zone ▾"; highlighted: page.d.zones.drawing
                    onClicked: shapes.open()
                    Menu { id: shapes; y: newZone.height                     // the shape of the new zone
                        Repeater { model: [["polygon", "Draw (polygon)"], ["rectangle", "Rectangle"], ["triangle", "Triangle"], ["circle", "Circle"]]
                            MenuItem { text: modelData[1]
                                onTriggered: { page.frame.act(() => Julia.new_zone(modelData[0])); page.frame.focusCanvas() } } } } } }
            RowLayout { Layout.columnSpan: 3
                Button { text: "↑"; onClicked: page.frame.act(() => Julia.swap_zone(-1)) }
                Button { text: "↓"; onClicked: page.frame.act(() => Julia.swap_zone(1)) }
                Button { text: "delete"; onClicked: page.frame.act(() => Julia.delete_zone()) } }
            RowLayout { Layout.columnSpan: 3
                Button { text: "undo"; onClicked: page.frame.act(() => Julia.undo()) }
                Button { text: "redo"; onClicked: page.frame.act(() => Julia.redo()) } }
            RowLayout { Layout.columnSpan: 3
                CheckBox { text: "snap grid"; checked: page.d.zones.grid; onToggled: page.frame.act(() => Julia.snapping("grid", checked)) }
                CheckBox { text: "snap shapes"; checked: page.d.zones.shapes; onToggled: page.frame.act(() => Julia.snapping("shapes", checked)) } }
        }
        Label { Layout.fillWidth: true; wrapMode: Text.WordWrap; opacity: 0.6
            text: "Domain: drag the white handle, off its upper-right corner, or type its size; a width extrudes the drawing along y (blank: 2D). + New zone: draw a polygon (click vertices; first vertex or Enter: close), a rectangle (two corners), a triangle (three corners) or a circle (centre, then a point on it). Click inside a zone to select it. Drag a vertex (its coordinates are then typed above), a circle's centre or its handle; click an edge to insert a vertex, right-click one to delete it; Backspace/Esc: undo the last vertex / cancel; Cmd/Ctrl+Z: undo. A new zone is cut out of the zones under it (later zones win where they still overlap). Pan: drag the empty canvas, the middle button or two fingers; zoom: scroll or pinch; Fit view recentres." }
        Label { Layout.fillWidth: true; wrapMode: Text.WordWrap; text: page.d.zones.summary }
    } }

    // reports the picture's size. It loads at once, inside the refresh that set its source, so the report (another
    // refresh) waits until that one is done: called directly, it was a binding loop on `source`
    Image { visible: false; source: page.d.backdrop ? page.d.backdrop.url : ""
        onStatusChanged: if (status === Image.Ready && page.d.backdrop && !page.d.backdrop.loaded)
                             Qt.callLater(page.frame.act, () => Julia.backdrop_size(implicitWidth, implicitHeight)) }
    FileDialog { id: imageDialog; fileMode: FileDialog.OpenFile; currentFolder: startdir
        nameFilters: ["Images (*.png *.jpg *.jpeg *.bmp *.gif *.tif *.tiff)"]
        onAccepted: page.frame.act(() => Julia.set_backdrop(selectedFile.toString())) }
}
