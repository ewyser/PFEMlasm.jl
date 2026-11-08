// Copied from EasyDraw.jl @ 7cca3ad : src/pages/options/OptionsPage.qml; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
// The Options page (options.jl): the catalog (Load catalog…), then its options, page by page. Its data is
// `frame.panel.data` (page_json); it calls its own Julia functions (page_calls).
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
        RowLayout { Layout.fillWidth: true
            Label { text: "Catalog"; font.bold: true; Layout.fillWidth: true }
            Button { text: "Load catalog…"; onClicked: catalogDialog.open()            // what zones, sides, options, run offer
                ToolTip.visible: hovered; ToolTip.text: "the zone properties, boundary kinds, options and run settings, from a catalog TOML file (e.g. your solver's)" } }
        Label { text: "This catalog has no options."; visible: page.d.none; opacity: 0.6 }
        Label { text: "Options"; font.bold: true; visible: !page.d.none; Layout.topMargin: 6 }
        ComboBox { model: page.d.sections; currentIndex: page.d.section; Layout.fillWidth: true
            visible: !page.d.none; onActivated: (i) => page.frame.act(() => Julia.set_section(i)) }
        Label { text: "Ticked fields override the default; picking or typing a value ticks the box."; opacity: 0.6; wrapMode: Text.WordWrap; Layout.fillWidth: true
            visible: !page.d.none }
        Repeater { model: page.d.rows
            delegate: ColumnLayout { Layout.fillWidth: true
                property var row: modelData
                RowLayout { Layout.fillWidth: true
                    CheckBox { checked: row.checked; onToggled: page.frame.act(() => Julia.tick_option(row.key, checked)) }
                    Label { text: row.label; font.bold: row.kind === "list"; Layout.preferredWidth: 110 }
                    ComboBox { visible: row.kind === "menu"; model: row.values; currentIndex: row.index; Layout.fillWidth: true
                        onActivated: (i) => page.frame.act(() => Julia.set_option(row.key, i)) }
                    TextField { visible: row.kind === "numeric"; text: row.text; Layout.fillWidth: true
                        onEditingFinished: page.frame.act(() => Julia.type_option(row.key, text)) }
                    ComboBox { visible: row.kind === "numeric"; model: row.values; displayText: "presets"; Layout.preferredWidth: 90
                        onActivated: (i) => page.frame.act(() => Julia.set_option(row.key, i)) } }
                GridLayout { visible: row.kind === "list"; columns: 2; Layout.leftMargin: 30
                    Repeater { model: row.kind === "list" ? row.values : []
                        delegate: CheckBox { text: modelData; checked: row.picks[index]
                            onToggled: page.frame.act(() => Julia.tick_value(row.key, index, checked)) } } } } }
    } }
    FileDialog { id: catalogDialog; fileMode: FileDialog.OpenFile; nameFilters: ["TOML files (*.toml)"]; currentFolder: startdir
        onAccepted: page.frame.act(() => Julia.load_catalog(selectedFile.toString())) }
}
