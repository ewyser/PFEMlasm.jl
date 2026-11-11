// PFEM: new in PFEMDraw (not in EasyDraw). The Boundaries page (boundaries.jl): a kind per side, the groups of nodes
// picked on the mesh, and the legend of the conditions drawn on the canvas. Its data is `frame.panel.data` (page_json);
// it calls its own Julia functions (page_calls) and the frame's (undo, redo).
import QtQuick
import QtQuick.Controls
import QtQuick.Layouts
import jlqml
import "../options"

Item {
    id: page
    required property var frame
    property var d: frame.panel.data
    property color ink: frame.palette.text                  // the window's text colour (dark mode too)
    property bool busy: false                               // meshing
    ScrollView { anchors.fill: parent; contentWidth: availableWidth; clip: true
    ColumnLayout { width: parent.width
        Label { text: "Sides"; font.bold: true; visible: page.d.sidekinds.length > 0 }
        Repeater { model: page.d.sides                         // each side of the domain: its boundary kind
            delegate: RowLayout { Layout.fillWidth: true
                Rectangle { width: 14; height: 4; color: modelData.color }
                Label { text: modelData.side; Layout.preferredWidth: 110 }
                ComboBox { model: page.d.sidekinds; currentIndex: modelData.index; Layout.fillWidth: true
                    onActivated: (i) => page.frame.act(() => Julia.set_side(modelData.side, i)) } } }
        Label { text: "A side holds the nodes lying on it; a group replaces that for its nodes."
            opacity: 0.6; wrapMode: Text.WordWrap; Layout.fillWidth: true; visible: page.d.sidekinds.length > 0 && page.d.kinds.length > 0 }
        OptionGroups { frame: page.frame; groups: page.d.options; Layout.fillWidth: true; visible: page.d.options.length > 0 }   // the catalog's boundary options
        // the mesh: generated here or on the Mesh page
        Label { text: "Nodes"; font.bold: true; Layout.topMargin: 8 }
        RowLayout { visible: !page.d.ready; Layout.fillWidth: true
            Button { id: generate; text: page.busy || page.d.job.running ? "Meshing…" : "Generate mesh"; highlighted: true
                enabled: !page.busy && !page.d.job.running
                onClicked: { page.busy = true; meshing.start() } }
            BusyIndicator { running: page.busy; visible: page.busy; Layout.preferredHeight: generate.height; Layout.preferredWidth: generate.height } }
        Timer { id: meshing; interval: 50; onTriggered: { page.frame.act(() => Julia.boundary_mesh()); page.busy = false } }
        // PFEM: while it meshes on another thread, its stage and a progress bar, polled
        ColumnLayout { visible: page.d.job.running; Layout.fillWidth: true
            ProgressBar { from: 0; to: 1; value: page.d.job.fraction; indeterminate: page.d.job.fraction < 0; Layout.fillWidth: true }
            Label { text: page.d.job.text + " · " + page.d.job.elapsed; opacity: 0.7; wrapMode: Text.WordWrap; Layout.fillWidth: true } }
        Timer { interval: 150; repeat: true; running: page.d.job.running; onTriggered: page.frame.act(() => Julia.boundary_poll()) }
        Label { text: page.d.info; visible: page.d.info !== ""; wrapMode: Text.WordWrap; Layout.fillWidth: true
            color: page.d.state === "error" ? "firebrick" : page.ink; opacity: 0.7 }
        // the legend: each condition's symbol on the canvas and its number of boundary nodes
        Repeater { model: page.d.legend
            delegate: RowLayout { Layout.fillWidth: true
                Canvas { width: 16; height: 16; contextType: "2d"
                    onPaint: { var c = getContext("2d"); c.reset(); c.strokeStyle = modelData.color; c.fillStyle = modelData.color; c.lineWidth = 3
                        if (modelData.shape === "square") c.fillRect(3, 3, 10, 10)
                        else if (modelData.shape === "vbar") { c.beginPath(); c.moveTo(8, 1); c.lineTo(8, 15); c.stroke() }
                        else if (modelData.shape === "hbar") { c.beginPath(); c.moveTo(1, 8); c.lineTo(15, 8); c.stroke() }
                        else if (modelData.shape === "diamond") { c.beginPath(); c.moveTo(8, 2); c.lineTo(14, 8); c.lineTo(8, 14); c.lineTo(2, 8); c.closePath(); c.fill() }
                        else { c.lineWidth = 2; c.beginPath(); c.arc(8, 8, 5, 0, 2*Math.PI); c.stroke() } } }
                Label { text: modelData.text; Layout.fillWidth: true } } }
        Label { text: page.d.error; color: "firebrick"; visible: page.d.error !== ""; wrapMode: Text.WordWrap; Layout.fillWidth: true }
        // groups of nodes, picked on the mesh: a click (nearest boundary node), a box or a lasso
        Label { text: "Groups of nodes"; font.bold: true; Layout.topMargin: 8; visible: page.d.kinds.length > 0 }
        Label { text: page.d.pick ? "Click a boundary node, or drag a box or a lasso on the canvas; then New group. Only nodes on the boundary are picked. A node in several groups is held as each of them holds it."
                                  : "Generate the mesh to pick nodes."
            visible: page.d.kinds.length > 0; opacity: 0.6; wrapMode: Text.WordWrap; Layout.fillWidth: true }
        RowLayout { visible: page.d.kinds.length > 0 && page.d.pick; Layout.fillWidth: true
            Label { text: "Drag picks" }
            RadioButton { text: "box"; checked: !page.d.lasso; onClicked: page.frame.act(() => Julia.set_pickmode(0)) }
            RadioButton { text: "lasso"; checked: page.d.lasso; onClicked: page.frame.act(() => Julia.set_pickmode(1)) } }
        RowLayout { visible: page.d.kinds.length > 0 && page.d.pick; Layout.fillWidth: true
            Label { text: page.d.picked > 0 ? page.d.picked + " picked" : "none picked"; Layout.preferredWidth: 90
                color: page.d.picked > 0 ? "#d2691e" : page.ink }
            ComboBox { id: newkind; model: page.d.kinds; Layout.fillWidth: true }
            Button { text: "New group"; enabled: page.d.picked > 0; onClicked: page.frame.act(() => Julia.add_group(newkind.currentIndex)) } }
        Repeater { model: page.d.groups                        // each group: its kind's colour, name, kind, nodes on this mesh, delete
            delegate: RowLayout { Layout.fillWidth: true
                Rectangle { width: 14; height: 14; radius: 7; color: "transparent"; border.color: modelData.color; border.width: 2 }
                TextField { text: modelData.name; Layout.preferredWidth: 80
                    onEditingFinished: page.frame.act(() => Julia.rename_group(index, text)) }
                ComboBox { model: page.d.kinds; currentIndex: modelData.kind; Layout.fillWidth: true
                    onActivated: (j) => page.frame.act(() => Julia.set_group_kind(index, j)) }
                Label { text: modelData.count === "" ? "" : modelData.count + " nodes"; opacity: 0.7 }
                Button { text: "×"; flat: true; onClicked: page.frame.act(() => Julia.delete_group(index)) } } }
        // PFEM: each group's values its kind takes (the catalog's group fields), under the group list
        Repeater { model: page.d.groups
            delegate: RowLayout { id: grow; Layout.fillWidth: true; visible: modelData.fields.length > 0
                property int group: index
                Label { text: modelData.name + ":"; Layout.preferredWidth: 90; opacity: 0.8 }
                Repeater { model: modelData.fields
                    delegate: RowLayout {
                        Label { text: modelData.label }
                        TextField { text: modelData.text; placeholderText: "free"; Layout.preferredWidth: 80
                            onEditingFinished: page.frame.act(() => Julia.set_group_value(grow.group, modelData.key, text)) } } } } }
        RowLayout { Layout.topMargin: 8
            Button { text: "undo"; onClicked: page.frame.act(() => Julia.undo()) }
            Button { text: "redo"; onClicked: page.frame.act(() => Julia.redo()) } }
    } }
}
