// PFEM: new in PFEMDraw (not in EasyDraw). The Workflow page (workflow.jl): the run's stages, in order, each a box with
// its settings, moved up or down or removed, and a stage added at the end. Its data is `frame.panel.data` (page_json);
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
        Label { text: "This catalog has no stages."; visible: page.d.none; opacity: 0.6 }
        Label { text: "Stages"; font.bold: true; visible: !page.d.none }
        Label { text: "The problem is solved stage after stage, each from the state the previous one left."; opacity: 0.6
            wrapMode: Text.WordWrap; Layout.fillWidth: true; visible: !page.d.none }
        Repeater { model: page.d.stages
            delegate: GroupBox { Layout.fillWidth: true; Layout.topMargin: 4
                property int stage: index
                title: modelData.title
                ColumnLayout { anchors.fill: parent
                    Repeater { model: modelData.rows
                        delegate: RowLayout { Layout.fillWidth: true
                            Label { text: modelData.label; Layout.preferredWidth: 130 }
                            ComboBox { visible: modelData.kind === "menu"; model: modelData.values; currentIndex: modelData.index; Layout.fillWidth: true
                                onActivated: (i) => page.frame.act(() => Julia.pick_stage(stage, modelData.key, i)) }
                            TextField { visible: modelData.kind === "text"; text: modelData.value; Layout.fillWidth: true
                                onEditingFinished: page.frame.act(() => Julia.set_stage(stage, modelData.key, text)) } } }
                    RowLayout {
                        Button { text: "↑"; enabled: stage > 0; onClicked: page.frame.act(() => Julia.move_stage(stage, -1)) }
                        Button { text: "↓"; enabled: stage < page.d.stages.length - 1; onClicked: page.frame.act(() => Julia.move_stage(stage, 1)) }
                        Button { text: "Remove"; onClicked: page.frame.act(() => Julia.remove_stage(stage)) } } } } }
        Button { text: "+ Add stage"; visible: !page.d.none; highlighted: page.d.stages.length === 0; Layout.topMargin: 8
            onClicked: page.frame.act(() => Julia.add_stage()) }
    } }
}
