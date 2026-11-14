// PFEM: new in PFEMDraw. Option rows by section, each under its heading (option_groups): a check box, the label, and a
// drop-down, a numeric field with presets or a list of check boxes. Used by the Options, Physics and Boundaries pages;
// its calls are the frame's (set_option, type_option, tick_option, tick_value).
import QtQuick
import QtQuick.Controls
import QtQuick.Layouts
import jlqml

ColumnLayout {
    id: box
    required property var frame
    required property var groups
    Repeater { model: box.groups
        delegate: ColumnLayout { Layout.fillWidth: true
            property var group: modelData
            Label { text: group.name; font.bold: true; font.capitalization: Font.Capitalize; Layout.topMargin: 8; visible: group.name !== "" }
            Repeater { model: group.rows
                delegate: ColumnLayout { Layout.fillWidth: true
                    property var row: modelData
                    RowLayout { Layout.fillWidth: true
                        CheckBox { checked: row.checked; onToggled: box.frame.act(() => Julia.tick_option(row.key, checked)) }
                        Label { text: row.label; font.bold: row.kind === "list"; Layout.preferredWidth: 110 }
                        ComboBox { visible: row.kind === "menu"; model: row.values; currentIndex: row.index; Layout.fillWidth: true
                            onActivated: (i) => box.frame.act(() => Julia.set_option(row.key, i)) }
                        TextField { visible: row.kind === "numeric"; text: row.text; Layout.fillWidth: true
                            onEditingFinished: box.frame.act(() => Julia.type_option(row.key, text)) }
                        ComboBox { visible: row.kind === "numeric"; model: row.values; displayText: "presets"; Layout.preferredWidth: 90
                            onActivated: (i) => box.frame.act(() => Julia.set_option(row.key, i)) } }
                    GridLayout { visible: row.kind === "list"; columns: 2; Layout.leftMargin: 30
                        Repeater { model: row.kind === "list" ? row.values : []
                            delegate: CheckBox { text: modelData; checked: row.picks[index]
                                onToggled: box.frame.act(() => Julia.tick_value(row.key, index, checked)) } } } } } } }
}
