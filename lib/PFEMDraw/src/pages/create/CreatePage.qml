// Copied from EasyDraw.jl @ 7cca3ad : src/pages/create/CreatePage.qml; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
// The Create page (create.jl): the run settings (when the window assigns values), the checks, Create… and Cancel. Its
// data is `frame.panel.data` (page_json); it calls its own Julia functions (page_calls) and the frame's (cancel).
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
    GridLayout { width: parent.width; columns: 2; columnSpacing: 8
        Label { text: "Run"; font.bold: true; visible: page.d.fields.length > 0; Layout.columnSpan: 2 }
        Repeater { model: page.d.fields                        // a drop-down or a text field each
            delegate: RowLayout { Layout.columnSpan: 2
                Label { text: modelData.label; Layout.preferredWidth: 160 }
                ComboBox { visible: modelData.kind === "menu"; model: modelData.values; currentIndex: modelData.index; Layout.fillWidth: true
                    onActivated: (i) => page.frame.act(() => Julia.pick_run(modelData.key, i)) }
                TextField { visible: modelData.kind === "text"; text: modelData.value; Layout.fillWidth: true
                    onEditingFinished: page.frame.act(() => Julia.set_run(modelData.key, text)) } } }
        Label { text: "Checks"; font.bold: true; Layout.columnSpan: 2; Layout.topMargin: page.d.fields.length > 0 ? 8 : 0 }
        Label { text: page.d.errors; color: "firebrick"; visible: text !== ""; wrapMode: Text.WordWrap; Layout.columnSpan: 2; Layout.fillWidth: true }
        Label { text: page.d.warnings; color: "darkorange"; visible: text !== ""; wrapMode: Text.WordWrap; Layout.columnSpan: 2; Layout.fillWidth: true }
        Label { text: page.d.info; wrapMode: Text.WordWrap; Layout.columnSpan: 2; Layout.fillWidth: true }
        Label { text: "folder: " + page.d.folder; visible: page.d.folder !== ""; wrapMode: Text.WrapAnywhere
            opacity: 0.6; Layout.columnSpan: 2; Layout.fillWidth: true; Layout.topMargin: 8 }
        RowLayout { Layout.columnSpan: 2; Layout.topMargin: 8
            Button { text: "Create…"; highlighted: true; onClicked: { if (Julia.ready()) folderDialog.open(); page.frame.refresh() } }
            Button { text: "Cancel"; onClicked: { Julia.cancel(); Qt.quit() } } }
        Label { text: "Create…: choose or make a folder; what was drawn is written there."
            opacity: 0.6; wrapMode: Text.WordWrap; Layout.columnSpan: 2; Layout.fillWidth: true }
    } }
    FolderDialog { id: folderDialog; currentFolder: startdir                               // Create…: the folder
        onAccepted: { if (Julia.create(selectedFolder.toString())) Qt.quit(); else page.frame.refresh() } }
}
