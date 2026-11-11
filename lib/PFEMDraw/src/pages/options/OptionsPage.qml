// Copied from EasyDraw.jl @ 7cca3ad : src/pages/options/OptionsPage.qml; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
// The Options page (options.jl): the catalog's options, every section under its heading (PFEM: no Load catalog…,
// the host's catalog is fixed). Its data is
// `frame.panel.data` (page_json); it calls its own Julia functions (page_calls).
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
        Label { text: "This catalog has no options."; visible: page.d.none; opacity: 0.6 }
        Label { text: "Options"; font.bold: true; visible: !page.d.none }
        Label { text: "Ticked fields override the default; picking or typing a value ticks the box."; opacity: 0.6; wrapMode: Text.WordWrap; Layout.fillWidth: true
            visible: !page.d.none }
        OptionGroups { frame: page.frame; groups: page.d.groups; Layout.fillWidth: true }   // PFEM: every section, under its heading
    } }
}
