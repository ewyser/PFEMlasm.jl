// Copied from EasyDraw.jl @ 7cca3ad : src/pages/physics/PhysicsPage.qml; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
// The Physics page (physics.jl): the selected zone's values, their defaults and a boundary kind per side. Its data is
// `frame.panel.data` (page_json); it calls its own Julia functions (page_calls) and the frame's (undo, redo, select_zone).
import QtQuick
import QtQuick.Controls
import QtQuick.Layouts
import jlqml

Item {
    id: page
    required property var frame
    property var d: frame.panel.data
    ScrollView { anchors.fill: parent; contentWidth: availableWidth; clip: true
    GridLayout { width: parent.width; columns: 3; columnSpacing: 8
        Label { text: "Zones"; font.bold: true; Layout.columnSpan: 3 }
        RowLayout { Layout.columnSpan: 3; Layout.fillWidth: true
            Rectangle { width: 16; height: 16; radius: 3; color: page.d.zones.color; visible: page.d.zones.color !== "" }   // its colour on the canvas
            ComboBox { model: page.d.zones.names; currentIndex: page.d.zones.selected; Layout.fillWidth: true
                onActivated: (i) => page.frame.act(() => Julia.select_zone(i)) } }
        Label { text: page.d.note; visible: page.d.note !== ""; opacity: 0.6; wrapMode: Text.WordWrap; Layout.columnSpan: 3; Layout.fillWidth: true }
        Repeater { model: page.d.props                         // the selected zone's values (blank: the default)
            delegate: RowLayout { Layout.columnSpan: 3
                Label { text: modelData.label; Layout.preferredWidth: 90 }
                TextField { text: modelData.value; placeholderText: "default"; Layout.preferredWidth: 110
                    onEditingFinished: page.frame.act(() => Julia.set_prop(modelData.key, text)) }
                Label { text: modelData.default; opacity: 0.6 } } }
        Label { text: "Defaults"; font.bold: true; Layout.columnSpan: 3; Layout.topMargin: 8; visible: page.d.defaults.length > 0 }
        Repeater { model: page.d.defaults                      // where a zone sets no value (blank: the catalog's)
            delegate: RowLayout { Layout.columnSpan: 3
                Label { text: modelData.label; Layout.preferredWidth: 90 }
                TextField { text: modelData.value; placeholderText: "catalog's"; Layout.preferredWidth: 110
                    onEditingFinished: page.frame.act(() => Julia.set_default(modelData.key, text)) }
                Label { text: modelData.catalog; opacity: 0.6 } } }
        Label { text: "Boundaries"; font.bold: true; Layout.columnSpan: 3; Layout.topMargin: 8; visible: page.d.kinds.length > 0 }
        Repeater { model: page.d.bcs
            delegate: RowLayout { Layout.columnSpan: 3
                Label { text: modelData.side; Layout.preferredWidth: 130 }
                ComboBox { model: page.d.kinds; currentIndex: modelData.index; Layout.fillWidth: true
                    onActivated: (i) => page.frame.act(() => Julia.set_bc(modelData.side, i)) } } }
        RowLayout { Layout.columnSpan: 3; Layout.topMargin: 8
            Button { text: "undo"; onClicked: page.frame.act(() => Julia.undo()) }
            Button { text: "redo"; onClicked: page.frame.act(() => Julia.redo()) } }
        Label { Layout.columnSpan: 3; Layout.fillWidth: true; wrapMode: Text.WordWrap; opacity: 0.6
            text: "Click a zone on the canvas, or pick it in the list, to set its values; a blank value takes the default. The defaults apply wherever a zone sets no value; a blank default is the catalog's. Each side is drawn in its boundary kind's colour. Cmd/Ctrl+Z: undo." }
    } }
}
