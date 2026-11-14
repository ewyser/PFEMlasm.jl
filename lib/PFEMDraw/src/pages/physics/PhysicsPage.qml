// Copied from EasyDraw.jl @ 7cca3ad : src/pages/physics/PhysicsPage.qml; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
// The Physics page (physics.jl): the selected zone's values (PFEM: those in no section, then the catalog's sections,
// each a check box unrolling its options and values), their defaults and a boundary kind per side. Its data is
// `frame.panel.data` (page_json); it calls its own Julia functions (page_calls) and the frame's (undo, redo, select_zone).
import QtQuick
import QtQuick.Controls
import QtQuick.Layouts
import jlqml
import "../options"

Item {
    id: page
    // a zone value's row: its label, the value typed (blank: the default), the default beside it
    component PropRow: RowLayout { Layout.columnSpan: 3
        Label { text: modelData.label; Layout.preferredWidth: 90 }
        TextField { text: modelData.value; placeholderText: "default"; Layout.preferredWidth: 110
            onEditingFinished: page.frame.act(() => Julia.set_prop(modelData.key, text)) }
        Label { text: modelData.default; opacity: 0.6 } }
    required property var frame
    property var d: frame.panel.data
    ScrollView { anchors.fill: parent; contentWidth: availableWidth; clip: true
    GridLayout { width: parent.width; columns: 3; columnSpacing: 8
        Label { text: "Zone"; font.bold: true; Layout.columnSpan: 3 }
        RowLayout { Layout.columnSpan: 3; Layout.fillWidth: true
            Rectangle { width: 16; height: 16; radius: 3; color: page.d.zones.color; visible: page.d.zones.color !== "" }   // its colour on the canvas
            ComboBox { model: page.d.zones.names; currentIndex: page.d.zones.selected; Layout.fillWidth: true
                onActivated: (i) => page.frame.act(() => Julia.select_zone(i)) } }
        Label { text: page.d.note; visible: page.d.note !== ""; opacity: 0.6; wrapMode: Text.WordWrap; Layout.columnSpan: 3; Layout.fillWidth: true }
        Repeater { model: page.d.props                         // the selected zone's values in no section (blank: the default)
            delegate: PropRow { } }
        // PFEM: the catalog's sections, each a check box unrolling its options and the zone's values of that section
        Repeater { model: page.d.sections
            delegate: ColumnLayout { Layout.columnSpan: 3; Layout.fillWidth: true; Layout.topMargin: 6
                property var sec: modelData
                CheckBox { text: sec.label; checked: sec.on; font.bold: true
                    onToggled: page.frame.act(() => Julia.switch_section(sec.switch, checked)) }
                OptionGroups { frame: page.frame; groups: sec.options; Layout.fillWidth: true; Layout.leftMargin: 24; visible: sec.options.length > 0 }
                Repeater { model: sec.props
                    delegate: PropRow { Layout.leftMargin: 24 } } } }
        OptionGroups { frame: page.frame; groups: page.d.options; Layout.columnSpan: 3; Layout.fillWidth: true   // in no section
            visible: page.d.options.length > 0 }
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
            text: "Click a zone on the canvas, or pick it in the list, to set its values; a blank value takes the default." + (page.d.kinds.length > 0 ? " Each side is drawn in its boundary kind's colour." : "") + " Cmd/Ctrl+Z: undo." }
    } }
}
