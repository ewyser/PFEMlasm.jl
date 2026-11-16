// PFEM: new in PFEMDraw (not in EasyDraw). The Workflow page (workflow.jl): the sequence's entries, in order (a
// program's periods, as its catalog names them), each a box with its settings, moved up or down or removed, and one added at the end. Its data is `frame.panel.data` (page_json);
// it calls its own Julia functions (page_calls).
import QtQuick
import QtQuick.Controls
import QtQuick.Layouts
import jlqml

Item {
    id: page
    required property var frame
    property var d: frame.panel.data
    ScrollView { anchors.fill: parent; contentWidth: availableWidth; clip: true
    ColumnLayout { width: parent.width
        Label { text: "This catalog has no sequence."; visible: page.d.none; opacity: 0.6 }
        Label { text: page.d.heading; font.bold: true; visible: !page.d.none }
        Label { text: "The model goes through these in order, each from the state the previous one left."; opacity: 0.6
            wrapMode: Text.WordWrap; Layout.fillWidth: true; visible: !page.d.none }
        Repeater { model: page.d.entries
            delegate: GroupBox { Layout.fillWidth: true; Layout.topMargin: 4
                property int entry: index
                title: modelData.title
                ColumnLayout { anchors.fill: parent
                    Repeater { model: modelData.rows
                        delegate: RowLayout { Layout.fillWidth: true
                            Label { text: modelData.label; Layout.preferredWidth: 130 }
                            ComboBox { visible: modelData.kind === "menu"; model: modelData.values; currentIndex: modelData.index; Layout.fillWidth: true
                                onActivated: (i) => page.frame.act(() => Julia.pick_entry(entry, modelData.key, i)) }
                            TextField { visible: modelData.kind === "text"; text: modelData.value; Layout.fillWidth: true
                                onEditingFinished: page.frame.act(() => Julia.set_entry(entry, modelData.key, text)) } } }
                    RowLayout {
                        Button { text: "↑"; enabled: entry > 0; onClicked: page.frame.act(() => Julia.move_entry(entry, -1)) }
                        Button { text: "↓"; enabled: entry < page.d.entries.length - 1; onClicked: page.frame.act(() => Julia.move_entry(entry, 1)) }
                        Button { text: "Remove"; onClicked: page.frame.act(() => Julia.remove_entry(entry)) } } } } }
        Button { text: page.d.add; visible: !page.d.none; highlighted: page.d.entries.length === 0; Layout.topMargin: 8
            onClicked: page.frame.act(() => Julia.add_entry()) }
    } }
}
