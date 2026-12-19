// BST_CHAT: Chat window for the Brainstorm "Assistant" tab (see bst_assistant.m and panel_assistant.m)
//
// Runs Claude Code or Codex without terminal, with the interface that these programs offer to other applications
// (JSON messages on the standard input and output), and displays the conversation with standard Swing components:
//  - Claude Code : claude -p --input-format stream-json --output-format stream-json --permission-prompt-tool stdio
//  - Codex       : codex app-server
//
// Executed by the Nashorn script engine included in the Java 8 of Matlab. No additional library is needed.
// The chat does not depend on the Matlab thread: it stays available while Matlab is busy.
// All the variables of this script are used only from the Swing thread, except in readLines() and writeLine().
//
// Files can be attached to a message (button "Attach", Ctrl+V, drag and drop): they are copied to the folder "attachments"
// of the workspace. Images and PDF are sent in the message when the program accepts them; the other files by their name.
//
// The functions called from Matlab are: create, launch, isRunning, setConnection, getState, getText, stop, dispose, attachFiles

// This function is part of the Brainstorm software:
// https://neuroimage.usc.edu/brainstorm
//
// Copyright (c) University of Southern California & McGill University
// This software is distributed under the terms of the GNU General Public License
// as published by the Free Software Foundation. Further details on the GPLv3
// license can be found at http://www.gnu.org/copyleft/gpl.html.

var Color = Java.type('java.awt.Color'), Font = Java.type('java.awt.Font'), Dimension = Java.type('java.awt.Dimension'),
    Insets = Java.type('java.awt.Insets'), BorderLayout = Java.type('java.awt.BorderLayout'), Cursor = Java.type('java.awt.Cursor'),
    RenderingHints = Java.type('java.awt.RenderingHints'), SwingUtils = Java.type('javax.swing.SwingUtilities'),
    JPanel = Java.type('javax.swing.JPanel'), JButton = Java.type('javax.swing.JButton'), JLabel = Java.type('javax.swing.JLabel'),
    JTextArea = Java.type('javax.swing.JTextArea'), JComboBox = Java.type('javax.swing.JComboBox'), JEditorPane = Java.type('javax.swing.JEditorPane'),
    JScrollPane = Java.type('javax.swing.JScrollPane'), ScrollPolicy = Java.type('javax.swing.ScrollPaneConstants'), BorderFactory = Java.type('javax.swing.BorderFactory'),
    JTextComponent = Java.type('javax.swing.text.JTextComponent'), View = Java.type('javax.swing.text.View'),
    InlineView = Java.type('javax.swing.text.html.InlineView'), HTMLEditorKit = Java.type('javax.swing.text.html.HTMLEditorKit'),
    HTMLFactory = Java.type('javax.swing.text.html.HTMLEditorKit.HTMLFactory'), KeyEvent = Java.type('java.awt.event.KeyEvent'),
    LayoutManager = Java.type('java.awt.LayoutManager'), GridBagLayout = Java.type('java.awt.GridBagLayout'), GridBagConstraints = Java.type('java.awt.GridBagConstraints'), DefaultListCellRenderer = Java.type('javax.swing.DefaultListCellRenderer'), Scrollable = Java.type('javax.swing.Scrollable'), SwingTimer = Java.type('javax.swing.Timer'),
    JavaString = Java.type('java.lang.String'), JavaThread = Java.type('java.lang.Thread'), UTF8 = Java.type('java.nio.charset.StandardCharsets').UTF_8;

var COL = {
    back: Color.WHITE, user: new Color(0xE3EDFD), code: new Color(0xF3F5F8), codeLine: new Color(0xE1E5EB), card: new Color(0xFFF9EA), cardLine: new Color(0xEBCB7A),
    text: new Color(0x1F2328), soft: new Color(0x66707B), error: new Color(0xB3261E), ok: new Color(0x1A7F37),
    accent: new Color(0x2563EB), accentOver: new Color(0x1D4FD1), line: new Color(0xD5DAE1), over: new Color(0xF0F4FA), off: new Color(0xC3CAD4), thumb: new Color(0xC9CFD8)
};
var MAX_LINES = 25;     // Lines of code displayed before clicking on "Show all"

// Interface
var ui = {size: 12, root: null, column: null, scroll: null, input: null, button: null, status: null, banner: null, model: null, models: [], effort: null, efforts: [], mode: null, modes: [], options: null, attach: null, lastDir: null, defaultModel: '', defaultEffort: '', isFilling: false};
// Process. "gen" identifies the current process: the messages of the previous ones are ignored
var proc = null, gen = 0, writer = null, backend = null, conf = {}, jExit = null, jAction = null, errTail = '';
// Conversation
var chat = {items: [], text: null, steps: null, cards: {}, queue: [], busy: false, action: '', sessionId: '', nSent: 0, isReady: false, files: [], isFileWarned: false};


// ===== HELPERS =====
function onSwing(fcn) {
    if (SwingUtils.isEventDispatchThread()) {
        return fcn();
    }
    var res = null, err = null;
    SwingUtils.invokeAndWait(function () { try { res = fcn(); } catch (e) { err = e; } });
    if (err !== null) {
        throw err;
    }
    return res;
}
function safe(fcn) {
    try {
        return fcn();
    } catch (e) {
        return 'ERROR: ' + e;
    }
}
function plural(n, name) { return n + ' ' + name + ((n > 1) ? 's' : ''); }
function baseName(path) { return ('' + path).replace(/[\/\\]+$/, '').replace(/^.*[\/\\]/, ''); }
function escapeHtml(s) { return s.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;'); }
// Fonts of Windows if they are available, otherwise standard fonts of Java
// StyleContext: the characters missing in the font are displayed with another one (with "new Font": empty squares)
function fontName(name, standard) { return (new Font(name, Font.PLAIN, 12).getFamily() == name) ? name : standard; }
var FONT_TEXT = fontName('Segoe UI', Font.SANS_SERIF), FONT_CODE = fontName('Consolas', Font.MONOSPACED);
function getFont(name, style, size) { return Java.type('javax.swing.text.StyleContext').getDefaultStyleContext().getFont(name, style, size); }
function font(style, delta) { return getFont(FONT_TEXT, style || Font.PLAIN, ui.size + (delta || 0)); }
function px(n) { return Math.round(n * ui.size / 12); }
// Ask Matlab to do something: see panel_assistant>ChatAction
function callMatlab(action) {
    jAction.setActionCommand(action);
    jAction.doClick(0);
}


// ===== LAYOUT =====
// The text components need to know their width to compute their height: the standard layouts do not support this
function boxHeight(comp, width) {
    if (comp instanceof JTextComponent) {
        comp.setSize(width, 100000);
        return comp.getPreferredSize().height;
    }
    var kind = comp.getClientProperty('kind'), ins = comp.getInsets(), w = width - ins.left - ins.right, h = 0, n = 0, i, d;
    if (kind == 'column') {
        for (i = 0; i < comp.getComponentCount(); i++) {
            if (comp.getComponent(i).isVisible()) {
                h += boxHeight(comp.getComponent(i), rowWidth(comp.getComponent(i), w)) + ((n++ > 0) ? comp.getClientProperty('gap') : 0);
            }
        }
        return h + ins.top + ins.bottom;
    } else if (kind == 'wrap') {
        return wrapRow(comp, w, null) + ins.top + ins.bottom;
    }
    return comp.getPreferredSize().height;
}
// The messages of the user are aligned on the right, and not larger than their text
function rowWidth(comp, width) {
    if (comp.getClientProperty('align') != 'right') {
        return width;
    }
    var ins = comp.getInsets(), txt = comp.getComponent(0);
    txt.setSize(100000, 100000);
    return Math.min(Math.round(width * 0.88), txt.getUI().getRootView(txt).getPreferredSpan(View.X_AXIS) + ins.left + ins.right + 4);
}
// Buttons on one line, or on multiple lines if there is not enough space
function wrapRow(comp, width, ins) {
    var x = 0, y = 0, h = 0, gap = px(6);
    for (var i = 0; i < comp.getComponentCount(); i++) {
        var c = comp.getComponent(i), d = c.getPreferredSize(), w = Math.min(d.width, width);
        if ((x > 0) && (x + w > width)) {
            x = 0;
            y += h + gap;
            h = 0;
        }
        if (ins !== null) {
            c.setBounds(ins.left + x, ins.top + y, w, d.height);
        }
        x += w + gap;
        h = Math.max(h, d.height);
    }
    return y + h;
}
var boxLayout = new (Java.extend(LayoutManager, {
    addLayoutComponent: function (name, comp) {},
    removeLayoutComponent: function (comp) {},
    minimumLayoutSize: function (parent) { return new Dimension(0, 0); },
    preferredLayoutSize: function (parent) {
        var w = (parent === ui.column) ? parent.getParent().getWidth() : parent.getWidth();
        return new Dimension(w, boxHeight(parent, Math.max(w, 50)));
    },
    layoutContainer: function (parent) {
        var ins = parent.getInsets(), w = parent.getWidth() - ins.left - ins.right, y = ins.top;
        if (parent.getClientProperty('kind') == 'wrap') {
            wrapRow(parent, w, ins);
            return;
        }
        for (var i = 0; i < parent.getComponentCount(); i++) {
            var c = parent.getComponent(i);
            if (c.isVisible()) {
                var cw = rowWidth(c, w), ch = boxHeight(c, cw);
                c.setBounds((c.getClientProperty('align') == 'right') ? (ins.left + w - cw) : ins.left, y, cw, ch);
                y += ch + parent.getClientProperty('gap');
            }
        }
    }
}))();

// Rounded rectangle with the size of the component
function paintRound(g, comp, background, line, radius) {
    var g2 = g.create(), r = px(radius);
    g2.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
    if (background) {
        g2.setColor(background);
        g2.fillRoundRect(0, 0, comp.getWidth() - 1, comp.getHeight() - 1, r, r);
    }
    if (line) {
        g2.setColor(line);
        g2.drawRoundRect(0, 0, comp.getWidth() - 1, comp.getHeight() - 1, r, r);
    }
    g2.dispose();
}
// Panel with rounded corners (background=null: transparent)
function box(kind, gap, background, line, pad) {
    var p = null;
    p = new (Java.extend(JPanel, {
        paintComponent: function (g) {
            if (background) {
                paintRound(g, p, background, line, 14);
            }
        }
    }))(boxLayout);
    p.setOpaque(false);
    p.putClientProperty('kind', kind);
    p.putClientProperty('gap', px(gap));
    p.setBorder(BorderFactory.createEmptyBorder(px(pad), px(pad), px(pad), px(pad)));
    return p;
}


// ===== COMPONENTS =====
// Text that can be selected, with the long words cut if necessary
function htmlPane(html, color) {
    var pane = new JEditorPane();
    pane.setEditorKit(new (Java.extend(HTMLEditorKit, {
        getViewFactory: function () {
            var factory = null;
            factory = new (Java.extend(HTMLFactory, {
                create: function (elem) {
                    var v = Java.super(factory).create(elem);
                    if (v.getClass().getName() == 'javax.swing.text.html.InlineView') {
                        var iv = null;
                        iv = new (Java.extend(InlineView, {
                            getMinimumSpan: function (axis) { return (axis == View.X_AXIS) ? 0 : Java.super(iv).getMinimumSpan(axis); }
                        }))(elem);
                        return iv;
                    }
                    return v;
                }
            }))();
            return factory;
        }
    }))());
    pane.putClientProperty(JEditorPane.HONOR_DISPLAY_PROPERTIES, true);
    pane.setFont(font());
    pane.setForeground(color || COL.text);
    pane.setEditable(false);
    pane.setOpaque(false);
    pane.setBorder(null);
    pane.setMargin(new Insets(0, 0, 0, 0));
    pane.addHyperlinkListener(function (ev) {
        if ((ev.getEventType() + '' == 'ACTIVATED') && /^https?:/.test('' + ev.getDescription())) {
            Java.type('java.awt.Desktop').getDesktop().browse(new java.net.URI(ev.getDescription()));
        }
    });
    pane.setText(html);
    return pane;
}
function textPane(txt, color) { return htmlPane(escapeHtml(txt).replace(/\n/g, '<br>'), color); }

function codeArea(code) {
    var area = new JTextArea(code);
    area.setFont(getFont(FONT_CODE, Font.PLAIN, ui.size));
    area.setForeground(COL.text);
    area.setEditable(false);
    area.setOpaque(false);
    area.setLineWrap(true);
    area.setTabSize(4);
    return area;
}
// Flat button with rounded corners. style: true or 'main' = blue, 'plain' = no border, otherwise white
function button(label, fcn, style) {
    var b = null, isMain = (style === true) || (style == 'main');
    b = new (Java.extend(JButton, {
        paintComponent: function (g) {
            var isOver = b.getModel().isRollover() && b.isEnabled();
            if (isMain) {
                paintRound(g, b, !b.isEnabled() ? COL.off : (isOver ? COL.accentOver : COL.accent), null, 12);
            } else {
                paintRound(g, b, isOver ? COL.over : ((style == 'plain') ? null : COL.back), (style == 'plain') ? null : (isOver ? COL.accent : COL.line), 12);
            }
            Java.super(b).paintComponent(g);
        }
    }))(label);
    b.setUI(new (Java.type('javax.swing.plaf.basic.BasicButtonUI'))());
    b.setFont(font(isMain ? Font.BOLD : Font.PLAIN));
    b.setForeground(isMain ? Color.WHITE : COL.text);
    b.setOpaque(false);
    b.setContentAreaFilled(false);
    b.setFocusPainted(false);
    b.setRolloverEnabled(true);
    b.setBorder(BorderFactory.createEmptyBorder(px(5), px(11), px(5), px(11)));
    b.setCursor(Cursor.getPredefinedCursor(Cursor.HAND_CURSOR));
    b.addActionListener(function (ev) { fcn(b); });
    return b;
}
// Menu without border: text and small arrow
function flatMenu(combo) {
    var ui_ = new (Java.extend(Java.type('javax.swing.plaf.basic.BasicComboBoxUI'), {
        createArrowButton: function () {
            var a = null;
            a = new (Java.extend(JButton, {
                paint: function (g) {
                    var g2 = g.create(), x = a.getWidth() / 2, y = a.getHeight() / 2, d = px(3);
                    g2.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
                    g2.setStroke(new (Java.type('java.awt.BasicStroke'))(1.3));
                    g2.setColor(combo.isEnabled() ? COL.soft : COL.off);
                    g2.drawLine(x - d, y - d / 2, x, y + d / 2);
                    g2.drawLine(x, y + d / 2, x + d, y - d / 2);
                    g2.dispose();
                }
            }))();
            a.setBorder(null);
            return a;
        },
        paintCurrentValueBackground: function (g, bounds, hasFocus) {}
    }))();
    combo.setUI(ui_);
    combo.setFont(font(Font.PLAIN, -1));    // After setUI, which resets the font
    combo.setOpaque(false);
    combo.setBackground(COL.back);
    combo.setForeground(COL.soft);
    combo.setBorder(BorderFactory.createEmptyBorder(px(2), px(3), px(2), 0));
    combo.setCursor(Cursor.getPredefinedCursor(Cursor.HAND_CURSOR));
}
// Thin scroll bar, without arrows
function flatScroll(scroll) {
    var bar = scroll.getVerticalScrollBar(), none = function () {
        var b = new JButton();
        b.setPreferredSize(new Dimension(0, 0));
        return b;
    };
    bar.setUI(new (Java.extend(Java.type('javax.swing.plaf.basic.BasicScrollBarUI'), {
        createIncreaseButton: none,
        createDecreaseButton: none,
        paintTrack: function (g, c, r) {},
        paintThumb: function (g, c, r) {
            if (c.isEnabled() && (bar.getMaximum() > bar.getVisibleAmount())) {
                var g2 = g.create();
                g2.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
                g2.setColor(COL.thumb);
                g2.fillRoundRect(r.x + px(1), r.y, r.width - px(3), r.height, px(6), px(6));
                g2.dispose();
            }
        }
    }))());
    bar.setPreferredSize(new Dimension(px(9), 0));
    bar.setBackground(COL.back);
    bar.setBorder(null);
    scroll.setBorder(null);
}
function link(label, fcn) {
    var b = new JLabel('<html><u>' + label + '</u>');
    b.setFont(font(Font.PLAIN, -1));
    b.setForeground(COL.soft);
    b.setCursor(Cursor.getPredefinedCursor(Cursor.HAND_CURSOR));
    b.addMouseListener(new (Java.extend(Java.type('java.awt.event.MouseAdapter'), {mouseClicked: function (ev) { fcn(b); }}))());
    return b;
}
function row(comps) {
    var p = box('wrap', 0, null, null, 0);
    comps.forEach(function (c) { p.add(c); });
    return p;
}
// Code with the number of lines limited (the hidden lines are always announced), or complete if isFull=true
function codeBox(code, title, isFull) {
    code = '' + code;
    var p = box('column', 4, COL.code, COL.codeLine, 8), lines = code.split('\n'), nShow = isFull ? lines.length : MAX_LINES;
    var head = [link('Copy', function (b) {
        Java.type('java.awt.Toolkit').getDefaultToolkit().getSystemClipboard().setContents(new (Java.type('java.awt.datatransfer.StringSelection'))(code), null);
        b.setText('Copied');
    })];
    if (title) {
        var lab = new JLabel(title);
        lab.setFont(font(Font.PLAIN, -1));
        lab.setForeground(COL.soft);
        head.unshift(lab);
    }
    p.add(row(head));
    var area = codeArea(lines.slice(0, nShow).join('\n'));
    p.add(area);
    if (lines.length > nShow) {
        p.add(row([link('Show all: ' + (lines.length - nShow) + ' more lines', function (b) {
            area.setText(code);
            b.getParent().setVisible(false);
            refresh(false);
        })]));
    }
    return p;
}


// ===== MARKDOWN =====
function inlineHtml(s) {
    var codes = [];
    s = s.replace(/`([^`]+)`/g, function (m, c) { codes.push(c); return '\u0001' + (codes.length - 1) + '\u0001'; });
    s = escapeHtml(s);
    s = s.replace(/\[([^\]]+)\]\(([^)\s]+)\)/g, function (m, t, u) { return /^https?:/.test(u) ? ('<a href="' + u + '">' + t + '</a>') : ('<b>' + t + '</b>'); });
    s = s.replace(/\*\*([^*]+)\*\*/g, '<b>$1</b>').replace(/(^|[\s(])\*([^*\s][^*]*)\*/g, '$1<i>$2</i>').replace(/(^|[\s(])_([^_\s][^_]*)_(?=[\s).,;:!?]|$)/g, '$1<i>$2</i>');
    return s.replace(/\u0001(\d+)\u0001/g, function (m, i) { return '<font face="Monospaced">' + escapeHtml(codes[+i]) + '</font>'; });
}
function cells(line) { return line.trim().replace(/^\||\|$/g, '').split('|').map(function (c) { return inlineHtml(c.trim()); }); }
function markdownHtml(md) {
    var lines = md.split('\n'), out = '', list = '', para = [], m;
    function endPara() {
        if (para.length > 0) {
            out += '<p style="margin-top:0;margin-bottom:' + px(5) + '">' + para.join('<br>') + '</p>';
            para = [];
        }
    }
    function endList() { if (list) { out += '</' + list + '>'; list = ''; } }
    for (var i = 0; i < lines.length; i++) {
        var l = lines[i];
        if (/^\s*\|.*\|\s*$/.test(l) && (i + 1 < lines.length) && /^\s*\|[\s:|-]+\|\s*$/.test(lines[i + 1])) {
            endPara(); endList();
            out += '<table border="1" cellspacing="0" cellpadding="3"><tr><th>' + cells(l).join('</th><th>') + '</th></tr>';
            for (i += 2; (i < lines.length) && /^\s*\|.*\|\s*$/.test(lines[i]); i++) {
                out += '<tr><td>' + cells(lines[i]).join('</td><td>') + '</td></tr>';
            }
            out += '</table>';
            i--;
        } else if ((m = /^#{1,6}\s+(.*)$/.exec(l))) {
            endPara(); endList();
            out += '<p style="margin-top:' + px(4) + ';margin-bottom:' + px(4) + '"><b>' + inlineHtml(m[1]) + '</b></p>';
        } else if ((m = /^\s*(?:([-*+])|\d+[.)])\s+(.*)$/.exec(l))) {
            endPara();
            var tag = m[1] ? 'ul' : 'ol';
            if (list != tag) {
                endList();
                // Keep the numbers when a list is interrupted by a block of code
                var n = parseInt(l, 10);
                out += '<' + tag + ((n > 1) ? (' start="' + n + '"') : '') + ' style="margin-top:0;margin-bottom:' + px(5) + ';margin-left:' + px(20) + '">';
                list = tag;
            }
            out += '<li>' + inlineHtml(m[2]) + '</li>';
        } else if (/^\s*$/.test(l)) {
            endPara();
        } else if (/^\s*(-{3,}|\*{3,})\s*$/.test(l)) {
            endPara(); endList();
            out += '<hr>';
        } else {
            if (!/^\s/.test(l)) {
                endList();
            }
            para.push(inlineHtml(l.replace(/^\s*>\s?/, '')));
        }
    }
    endPara(); endList();
    return out;
}
// Split in blocks of text and code
function splitBlocks(md) {
    var blocks = [], cur = [], lang = null;
    function flush(type) {
        var s = cur.join('\n');
        if ((type == 'code') || (s.trim().length > 0)) {
            blocks.push({type: type, lang: lang, src: s});
        }
        cur = [];
    }
    md.split('\n').forEach(function (l) {
        var m = /^\s*```\s*([\w+-]*)/.exec(l);
        if (m && (lang === null)) {
            flush('text');
            lang = m[1];
        } else if (m) {
            flush('code');
            lang = null;
        } else {
            cur.push(l);
        }
    });
    flush((lang === null) ? 'text' : 'code');
    return blocks;
}


// ===== CONVERSATION =====
// Update the display, and keep the last message visible if the user is not reading the previous ones
function refresh(isForce) {
    var bar = ui.scroll.getVerticalScrollBar(), isBottom = isForce || (bar.getValue() + bar.getVisibleAmount() >= bar.getMaximum() - px(60));
    ui.column.revalidate();
    ui.column.repaint();
    if (isBottom) {
        SwingUtils.invokeLater(function () {
            ui.scroll.validate();
            bar.setValue(bar.getMaximum());
        });
    }
}
function addItem(comp, role, txt) {
    var item = {role: role, text: txt, comp: comp};
    chat.items.push(item);
    ui.column.add(comp);
    return item;
}
function addUser(txt) {
    endText();
    var p = box('column', 0, COL.user, null, 8);
    p.add(textPane(txt));
    p.putClientProperty('align', 'right');
    addItem(p, 'user', txt);
    refresh(true);
}
function addNote(txt, color, comps) {
    endText();
    var p = box('column', 5, null, null, 2);
    p.add(textPane(txt, color || COL.soft));
    if (comps) {
        p.add(row(comps));
    }
    var item = addItem(p, 'note', txt);
    refresh(true);
    return item;
}
// Message of the assistant: grows while it is received
function appendText(delta) {
    if (chat.text === null) {
        chat.steps = null;
        chat.text = addItem(box('column', 6, null, null, 2), 'assistant', '');
        chat.text.blocks = [];
        chat.text.comp.setVisible(false);
    }
    chat.text.text += delta;
    chat.text.isDirty = true;
}
function setText(txt) {
    if (txt.trim().length == 0) {
        return;
    }
    appendText('');
    chat.text.text = txt;
}
function endText() {
    if (chat.text !== null) {
        chat.text.isDirty = true;
        renderText();
        chat.text = null;
    }
}
function renderText() {
    var item = chat.text;
    if ((item === null) || !item.isDirty) {
        return;
    }
    item.isDirty = false;
    var blocks = splitBlocks(item.text);
    for (var i = 0; i < blocks.length; i++) {
        var b = blocks[i], old = item.blocks[i];
        if (old && (old.type == b.type) && (old.src == b.src)) {
            b.comp = old.comp;
        } else if (old && (old.type == 'text') && (b.type == 'text')) {
            b.comp = old.comp;
            b.comp.setText(markdownHtml(b.src));
        } else {
            if (old) {
                item.comp.remove(old.comp);
            }
            b.comp = (b.type == 'code') ? codeBox(b.src, b.lang) : htmlPane(markdownHtml(b.src));
            item.comp.add(b.comp, i);
        }
    }
    for (var j = item.blocks.length - 1; j >= blocks.length; j--) {
        item.comp.remove(item.blocks[j].comp);
    }
    item.blocks = blocks;
    item.comp.setVisible(blocks.length > 0);
    refresh(false);
}
// Actions executed by the assistant, grouped on one line: click to get the details
function addStep(id, label) {
    endText();
    if (chat.steps === null) {
        var p = box('column', 2, null, null, 2), detail = textPane('', COL.soft);
        var lab = link('', function () { detail.setVisible(!detail.isVisible()); refresh(false); });
        p.add(row([lab]));
        p.add(detail);
        detail.setVisible(false);
        chat.steps = addItem(p, 'steps', '');
        chat.steps.list = [];
        chat.steps.update = function (steps) {
            var nErr = steps.list.filter(function (s) { return s.isError; }).length;
            steps.text = steps.list.map(function (s) { return (s.isError ? '✗ ' : (s.isDone ? '✓ ' : '• ')) + s.label; }).join('\n');
            lab.setText('<html><u>' + plural(steps.list.length, 'action') + (nErr ? (', ' + nErr + ' not completed') : '') + '</u>');
            detail.setText(escapeHtml(steps.text).replace(/\n/g, '<br>'));
        };
    }
    var step = {id: id, label: label, steps: chat.steps};
    chat.steps.list.push(step);
    chat.steps.update(chat.steps);
    setAction(label);
    refresh(false);
    return step;
}
function endStep(id, isError) {
    chat.items.forEach(function (item) {
        (item.list || []).forEach(function (s) {
            if (s.id == id) {
                s.isDone = true;
                s.isError = isError;
                item.update(item);
            }
        });
    });
    setAction('');
}

// ===== APPROVAL =====
// The action is executed only if the user clicks on "Approve": the program is waiting for this answer
function addApproval(id, sAsk, answer) {
    endText();
    chat.steps = null;
    var p = box('column', 7, COL.card, COL.cardLine, 9), item = null;
    p.add(htmlPane('<b>' + escapeHtml(sAsk.title) + '</b>' + (sAsk.info ? ('<br>' + escapeHtml(sAsk.info)) : '')));
    if (sAsk.file) {
        p.add(textPane(sAsk.file, COL.soft));
    }
    // Always complete: the user must be able to read everything before approving
    if (sAsk.code) {
        p.add(codeBox(sAsk.code, '', true));
    }
    function decide(isOk) {
        if (!chat.cards[id]) {
            return;
        }
        closeCard(id, (isOk ? '✓ Approved: ' : '✗ Rejected: ') + sAsk.short, isOk ? COL.ok : COL.error);
        answer(isOk);
        setAction('');
    }
    p.add(row([button('Approve', function () { decide(true); }, true), button('Reject', function () { decide(false); })]));
    item = addItem(p, 'approval', sAsk.title + '\n' + (sAsk.file || '') + (sAsk.info || '') + '\n' + (sAsk.code || ''));
    chat.cards[id] = item;
    setAction('Waiting for your approval');
    refresh(true);
    // Long code: start reading from the top
    SwingUtils.invokeLater(function () {
        SwingUtils.invokeLater(function () {
            if (p.getHeight() > ui.scroll.getViewport().getHeight()) {
                ui.scroll.getVerticalScrollBar().setValue(p.getY());
            }
        });
    });
}
// Question with predefined answers
function addQuestion(id, questions, answer) {
    endText();
    chat.steps = null;
    var answers = {}, iQuest = 0, p = box('column', 7, COL.card, COL.cardLine, 9);
    var item = addItem(p, 'question', '');
    chat.cards[id] = item;
    function next() {
        p.removeAll();
        if (iQuest >= questions.length) {
            var str = questions.map(function (q) { return answers[q.key]; }).join(', ');
            closeCard(id, '✓ Your answer: ' + str, COL.ok);
            answer(answers);
            return;
        }
        var q = questions[iQuest], checks = [];
        item.text = q.text + '\n' + q.options.map(function (o) { return o.label; }).join('\n');
        p.add(htmlPane('<b>' + escapeHtml(q.text) + '</b>'));
        function choose(str) {
            if (chat.cards[id] && (str.trim().length > 0)) {
                answers[q.key] = str;
                iQuest++;
                next();
            }
        }
        q.options.forEach(function (o) {
            if (q.isMulti) {
                var c = new (Java.type('javax.swing.JCheckBox'))(o.label);
                c.setFont(font());
                c.setOpaque(false);
                checks.push(c);
                p.add(c);
            } else {
                p.add(row([button(o.label, function () { choose(o.label); })]));
            }
            if (o.description) {
                p.add(textPane(o.description, COL.soft));
            }
        });
        var other = new (Java.type('javax.swing.JTextField'))(12);
        other.setFont(font());
        other.setToolTipText('Type another answer');
        p.add(textPane('Or type another answer:', COL.soft));
        function chooseOther() {
            var list = checks.filter(function (c) { return c.isSelected(); }).map(function (c) { return '' + c.getText(); });
            if (('' + other.getText()).trim()) {
                list.push('' + other.getText());
            }
            choose(list.join(', '));
        }
        other.addActionListener(function (ev) { chooseOther(); });
        p.add(row([other, button('Answer', chooseOther)]));
        refresh(true);
    }
    setAction('Waiting for your answer');
    next();
}
function closeCard(id, txt, color) {
    var item = chat.cards[id];
    if (!item) {
        return;
    }
    delete chat.cards[id];
    item.role = 'decision';
    item.text = txt;
    item.comp.removeAll();
    item.comp.putClientProperty('closed', true);
    // Replace the card with one line
    var i = ui.column.getComponentZOrder(item.comp), p = box('column', 0, null, null, 2);
    p.add(textPane(txt, color));
    ui.column.remove(item.comp);
    ui.column.add(p, i);
    item.comp = p;
    refresh(false);
}
function closeCards() {
    Object.keys(chat.cards).forEach(function (id) { closeCard(id, 'Request cancelled', COL.soft); });
}

// Description of an action, in the words of the user
function describeTool(name, input) {
    var file = input.file_path || input.notebook_path || input.path || '', n = name.replace(/^mcp__/, '').replace(/__/g, ': ');
    if (/(run_code|evaluate_matlab_code)$/.test(name)) {
        return {step: 'Run code in Brainstorm', title: 'Run this code in Brainstorm?', code: input.code};
    } else if (/(run_matlab_file|run_matlab_test_file)$/.test(name)) {
        return {step: 'Run ' + baseName(input.script_path), title: 'Run this file in Brainstorm?', code: input.script_path};
    } else if (/get_last_result$/.test(name)) {
        return {step: 'Read the last result', title: 'Read the last result of Brainstorm?'};
    }
    switch (name) {
        case 'Bash': case 'PowerShell':
            return {step: 'Run a command: ' + (input.description || ('' + input.command).split('\n')[0].substring(0, 80)), title: 'Run this command on your computer?', info: input.description, code: input.command};
        case 'Write':
            return {step: 'Write ' + baseName(file), title: 'Write this file?', file: file, code: input.content};
        case 'Edit': case 'MultiEdit': case 'NotebookEdit':
            var edits = input.edits || [input];
            return {step: 'Change ' + baseName(file), title: 'Change this file?', file: file, info: input.replace_all ? 'Replace everywhere in the file' : '', code: edits.map(function (e) {
                return ('' + (e.old_string || '')).split('\n').map(function (l) { return '- ' + l; }).concat(('' + (e.new_string || e.new_source || '')).split('\n').map(function (l) { return '+ ' + l; })).join('\n');
            }).join('\n\n')};
        case 'Read':
            return {step: 'Read ' + baseName(file), title: 'Read this file?', code: file};
        case 'Grep': case 'Glob':
            return {step: 'Search: ' + input.pattern, title: 'Search in this folder?', info: 'Search: ' + input.pattern, code: file};
        case 'WebFetch':
            return {step: 'Open ' + input.url, title: 'Open this web page?', code: input.url};
        case 'WebSearch':
            return {step: 'Search the web: ' + input.query, title: 'Search the web?', code: input.query};
        case 'ExitPlanMode':
            return {step: 'Propose a plan', title: 'Start working on this plan?', code: input.plan};
        case 'Skill':
            return {step: 'Use the skill: ' + (input.skill || input.command || ''), title: 'Use this skill?', code: '' + (input.skill || input.command || '')};
        // Internal tools
        case 'ToolSearch': case 'TodoWrite': case 'AskUserQuestion': case 'TaskCreate': case 'TaskUpdate':
            return {step: '', title: 'Allow this action: ' + n + '?', code: JSON.stringify(input, null, 2)};
    }
    return {step: n, title: 'Allow this action: ' + n + '?', code: JSON.stringify(input, null, 2)};
}


// ===== STATUS =====
function setAction(txt) {
    chat.action = txt;
    updateStatus();
}
function updateStatus() {
    var nDots = Math.floor(java.lang.System.currentTimeMillis() / 500) % 4, isWaiting = Object.keys(chat.cards).length > 0;
    ui.status.setText(!chat.busy ? ' ' : (' ' + (chat.action || 'Thinking') + (isWaiting ? '' : ['', '.', '..', '...'][nDots])));
    ui.button.setText(chat.busy ? 'Stop' : 'Send');
    ui.button.setEnabled(proc !== null);
    ui.model.setEnabled(proc !== null);
    ui.effort.setEnabled(proc !== null);
    ui.mode.setEnabled(proc !== null);
}
function startTurn(msg) {
    chat.busy = true;
    chat.nSent++;
    setAction('');
    backend.send(msg.text, msg.files);
}
function endTurn() {
    endText();
    closeCards();
    chat.steps = null;
    chat.busy = false;
    setAction('');
    refresh(false);
    if (chat.isRestartPending) {
        chat.isRestartPending = false;
        callMatlab('restart');
        return;
    }
    if (chat.queue.length > 0) {
        startTurn(chat.queue.shift());
    }
}
function sendMessage(txt) {
    txt = ('' + txt).trim();
    var files = chat.files;
    if (((txt.length == 0) && (files.length == 0)) || (proc === null)) {
        return;
    }
    // Attached files: always listed in the text, so that all the programs can open them, also later in the conversation
    if (files.length > 0) {
        txt = (txt || 'Look at the attached ' + ((files.length > 1) ? 'files.' : 'file.')) + '\n\nAttached files (in the workspace folder): ' +
              files.map(function (f) { return f.rel; }).join(', ');
        chat.files = [];
        showAttachments();
    }
    var msg = {text: txt, files: files};
    addUser(txt);
    // The messages written while the assistant is working are sent at the end
    if (chat.busy || !chat.isReady) {
        chat.queue.push(msg);
        updateStatus();
    } else {
        startTurn(msg);
    }
}


// ===== ATTACHED FILES =====
var MAX_ATTACH = 50 * 1024 * 1024;                                  // Larger files are not attached
var MAX_INLINE = {image: 3.5 * 1024 * 1024, pdf: 20 * 1024 * 1024};  // Larger files are sent by their name only (limits of the programs)
var IMAGE_TYPES = {png: 'image/png', jpg: 'image/jpeg', jpeg: 'image/jpeg', gif: 'image/gif', webp: 'image/webp'};
// JavaScript array from a Java list, a Java array, a JavaScript array or one element
function toArray(x) {
    if (x instanceof java.util.Collection) {
        return Java.from(x.toArray());
    }
    return Array.isArray(x) ? x : ((Java.isJavaObject(x) && x.getClass().isArray()) ? Java.from(x) : [x]);
}
function fileExt(name) { return (('' + name).indexOf('.') >= 0) ? ('' + name).replace(/^.*\./, '').toLowerCase() : ''; }
function fileKind(name) { var ext = fileExt(name); return IMAGE_TYPES[ext] ? 'image' : ((ext == 'pdf') ? 'pdf' : 'file'); }
function fileMime(f) { return IMAGE_TYPES[fileExt(f.name)] || ((f.kind == 'pdf') ? 'application/pdf' : 'application/octet-stream'); }
function fileSize(n) { return (n < 1024 * 1024) ? Math.max(1, Math.round(n / 1024)) + ' KB' : (Math.round(n / 1024 / 102.4) / 10) + ' MB'; }
// Image or PDF small enough to be sent in the message
function isInline(f) { return !!MAX_INLINE[f.kind] && (f.size <= MAX_INLINE[f.kind]); }
function fileBase64(f) { return '' + java.util.Base64.getEncoder().encodeToString(java.nio.file.Files.readAllBytes(new java.io.File(f.path).toPath())); }
// New file in the folder "attachments" of the workspace: name.ext, name_2.ext, name_3.ext...
function attachTarget(name) {
    var dir = new java.io.File(conf.workDir, 'attachments');
    dir.mkdirs();
    name = ('' + name).replace(/[\\\/:*?"<>|\s]+/g, '_');
    var ext = fileExt(name) ? '.' + fileExt(name) : '', base = name.slice(0, name.length - ext.length);
    var f = new java.io.File(dir, name);
    for (var i = 2; f.exists(); i++) {
        f = new java.io.File(dir, base + '_' + i + ext);
    }
    return f;
}
function addAttachment(f) {
    var rel = ('' + new java.io.File(conf.workDir).toPath().relativize(f.toPath())).replace(/\\/g, '/');
    chat.files.push({path: '' + f.getAbsolutePath(), rel: rel, name: '' + f.getName(), kind: fileKind(f.getName()), size: f.length()});
    // Reminder, once per session
    if (!chat.isFileWarned) {
        chat.isFileWarned = true;
        addNote(conf.localProvider ? 'Attached files stay on this computer: they are read by the local model.' :
                'Attached files are sent to the provider of ' + conf.label + ' with your message: do not attach patient data.');
    }
    showAttachments();
}
// Attach files to the next message: list of java.io.File or paths. Returns the number of files attached
function attachFiles(files) {
    return safe(function () {
        return onSwing(function () {
            var n = 0;
            if (!conf.workDir) {
                return n;
            }
            toArray(files).forEach(function (src) {
                src = (src instanceof java.io.File) ? src : new java.io.File('' + src);
                if (!src.isFile()) {
                    addNote('Not attached, this is not a file: ' + src.getName(), COL.error);
                } else if (src.length() > MAX_ATTACH) {
                    addNote('Not attached, larger than ' + fileSize(MAX_ATTACH) + ': ' + src.getName(), COL.error);
                } else {
                    try {
                        // Files already in the workspace are not copied
                        var dst = src.getCanonicalFile();
                        if (!dst.toPath().startsWith(new java.io.File(conf.workDir).getCanonicalFile().toPath())) {
                            dst = attachTarget(src.getName());
                            java.nio.file.Files.copy(src.toPath(), dst.toPath());
                        }
                        addAttachment(dst);
                        n++;
                    } catch (e) {
                        addNote('Not attached: ' + src.getName() + ' (' + e + ')', COL.error);
                    }
                }
            });
            return n;
        });
    });
}
// Image pasted from the clipboard: saved as PNG
function attachImage(img) {
    var w = img.getWidth(null), h = img.getHeight(null);
    var bi = new java.awt.image.BufferedImage(w, h, java.awt.image.BufferedImage.TYPE_INT_RGB), g = bi.createGraphics();
    g.setColor(Color.WHITE);
    g.fillRect(0, 0, w, h);
    g.drawImage(img, 0, 0, null);
    g.dispose();
    var f = attachTarget('pasted_' + new java.text.SimpleDateFormat('yyyyMMdd_HHmmss').format(new java.util.Date()) + '.png');
    Java.type('javax.imageio.ImageIO').write(bi, 'png', f);
    addAttachment(f);
}
// Ctrl+V: files or image of the clipboard. Returns false if the clipboard contains text: pasted normally in the message
function pasteClipboard() {
    var DataFlavor = Java.type('java.awt.datatransfer.DataFlavor');
    var clip = Java.type('java.awt.Toolkit').getDefaultToolkit().getSystemClipboard();
    try {
        if (clip.isDataFlavorAvailable(DataFlavor.javaFileListFlavor)) {
            attachFiles(clip.getData(DataFlavor.javaFileListFlavor));
            return true;
        }
        // Text copied from a document may also be available as an image: the text is preferred
        if (clip.isDataFlavorAvailable(DataFlavor.imageFlavor) && !clip.isDataFlavorAvailable(DataFlavor.stringFlavor)) {
            attachImage(clip.getData(DataFlavor.imageFlavor));
            return true;
        }
    } catch (e) {
        addNote('Cannot paste: ' + e, COL.error);
        return true;
    }
    return false;
}
// Files dropped on the messages or on the message box. Text dropped on the message box is inserted in it
function addDropTarget(comp, isText) {
    var DataFlavor = Java.type('java.awt.datatransfer.DataFlavor'), DnD = Java.type('java.awt.dnd.DnDConstants');
    var listener = new (Java.extend(Java.type('java.awt.dnd.DropTargetAdapter'), {
        drop: function (ev) {
            try {
                var t = ev.getTransferable();
                if (t.isDataFlavorSupported(DataFlavor.javaFileListFlavor) && (proc !== null)) {
                    ev.acceptDrop(DnD.ACTION_COPY);
                    attachFiles(t.getTransferData(DataFlavor.javaFileListFlavor));
                    ev.dropComplete(true);
                } else if (isText && t.isDataFlavorSupported(DataFlavor.stringFlavor)) {
                    ev.acceptDrop(DnD.ACTION_COPY);
                    ui.input.replaceSelection('' + t.getTransferData(DataFlavor.stringFlavor));
                    ev.dropComplete(true);
                } else {
                    ev.rejectDrop();
                }
            } catch (e) {
                ev.dropComplete(false);
            }
        }
    }))();
    new (Java.type('java.awt.dnd.DropTarget'))(comp, DnD.ACTION_COPY, listener, true);
}
function chooseFiles() {
    // First time: default folder of the system (a null argument would be ambiguous between the constructors)
    var JFileChooser = Java.type('javax.swing.JFileChooser'), fc = ui.lastDir ? new JFileChooser(ui.lastDir) : new JFileChooser();
    fc.setMultiSelectionEnabled(true);
    fc.setDialogTitle('Attach files to the next message');
    if (fc.showOpenDialog(ui.root) == 0) {
        ui.lastDir = fc.getCurrentDirectory();
        attachFiles(fc.getSelectedFiles());
    }
    ui.input.requestFocusInWindow();
}
// List of the files attached to the next message, at the top of the message box
function showAttachments() {
    ui.attach.removeAll();
    chat.files.forEach(function (f) {
        var label = new JLabel(f.name + ' (' + fileSize(f.size) + ')');
        label.setFont(font(Font.PLAIN, -1));
        label.setToolTipText(f.path);
        var line = new JPanel(new java.awt.FlowLayout(java.awt.FlowLayout.LEFT, px(6), 0));
        line.setOpaque(false);
        line.add(label);
        line.add(link('remove', function () {
            chat.files.splice(chat.files.indexOf(f), 1);
            showAttachments();
        }));
        ui.attach.add(line);
    });
    ui.attach.setVisible(chat.files.length > 0);
    ui.attach.revalidate();
    ui.attach.repaint();
}


// ===== MODEL =====
// Fill the menu of models: list = [{name, label}], name '' = default model of the program
function setModels(list, selected) {
    list = (Array.isArray(list) ? list : (list ? [list] : [])).filter(function (m) { return m && (m.name !== undefined); });
    if (!list.some(function (m) { return m.name == ''; })) {
        list.unshift({name: '', label: 'Default model'});
    }
    // Model saved in the preferences, not in the list anymore: keep it
    if (selected && !list.some(function (m) { return m.name == selected; })) {
        list.push({name: selected, label: selected});
    }
    // Other programs installed: switch with the same menu
    var clis = Array.isArray(conf.clis) ? conf.clis : (conf.clis ? [conf.clis] : []);
    list = list.concat(clis.map(function (c) { return {cli: c.name, label: 'Switch to ' + c.label + '...'}; }));
    ui.isFilling = true;
    ui.models = list;
    ui.model.removeAllItems();
    list.forEach(function (m) { ui.model.addItem('' + m.label); });
    ui.model.setSelectedIndex(Math.max(0, list.map(function (m) { return m.name; }).indexOf(selected || '')));
    ui.isFilling = false;
    showDefault(ui.model, ui.models, ui.defaultModel);
}
// Readable name of a model. Example: 'claude-opus-5-5' => 'Opus 5.5'
function modelName(id) {
    var known = ui.models.filter(function (m) { return m.name && (m.name == id); })[0];
    if (known) {
        return '' + known.label;
    }
    var m = /^claude-([a-z]+)-(\d+)(?:-(\d{1,2}))?(?:-\d{8})?(\[1m\])?$/.exec(id);
    return m ? (m[1].charAt(0).toUpperCase() + m[1].substring(1) + ' ' + m[2] + (m[3] ? '.' + m[3] : '') + (m[4] ? ' (1M)' : '')) : ('' + id);
}
// First item of the menus of models and efforts: add the name of the default value, reported by the program ('' if not known)
function showDefault(combo, list, id) {
    var i = list.map(function (m) { return m.name; }).indexOf(''), isModel = (combo === ui.model);
    if ((i < 0) || (!id && !list[i].def)) {
        return;
    }
    list[i].def = id;
    list[i].label = isModel ? ('Default' + (id ? ' (' + modelName(id) + ')' : ' model')) : ('Default effort' + (id ? ' (' + effortLabel(id).toLowerCase() + ')' : ''));
    if (('' + combo.getItemAt(i)) != list[i].label) {
        var sel = combo.getSelectedIndex(), wasFilling = ui.isFilling;
        ui.isFilling = true;
        combo.insertItemAt(list[i].label, i);
        combo.removeItemAt(i + 1);
        combo.setSelectedIndex(sel);
        ui.isFilling = wasFilling;
    }
}
// Selected by the user: used for the next messages, and saved in the Brainstorm preferences
function selectModel() {
    var m = ui.models[ui.model.getSelectedIndex()];
    if (ui.isFilling || !m) {
        return;
    }
    // Other program: Matlab asks for confirmation and restarts the assistant. Until then, show the current model
    if (m.cli) {
        ui.isFilling = true;
        ui.model.setSelectedIndex(Math.max(0, ui.models.map(function (x) { return x.name; }).indexOf(conf.model || '')));
        ui.isFilling = false;
        callMatlab('cli:' + m.cli);
        return;
    }
    if (m.name == (conf.model || '')) {
        return;
    }
    conf.model = m.name;
    callMatlab('model:' + conf.cli + ':' + m.name);
    updateEfforts();
    if (proc !== null) {
        // Programs that cannot change the model during a conversation: restarted with the new model, the conversation continues if possible
        if (backend.setModel(m.name) === false) {
            addNote('Model for the next messages: ' + m.label + '. ' + conf.label + ' restarts' + (chat.busy ? ' after this answer.' : '.'));
            if (chat.busy) {
                chat.isRestartPending = true;
            } else {
                callMatlab('restart');
            }
        } else {
            addNote('Model for the next messages: ' + (m.name ? m.label : 'default model of ' + conf.label));
        }
    }
}
function showModel(model) {
    ui.model.setToolTipText('<html>Model used by ' + conf.label + (model ? ':<br><b>' + escapeHtml('' + model) + '</b>' : ''));
    if (model && !conf.model) {
        ui.defaultModel = '' + model;
        showDefault(ui.model, ui.models, ui.defaultModel);
    }
    updateEfforts();
}
// Codex: each model has its own efforts (known after the program started)
function updateEfforts() {
    var list = (backend && backend.listEfforts) ? backend.listEfforts() : null;
    if (list) {
        setEfforts(list, conf.effort);
    }
}
function toList(list) { return (Array.isArray(list) ? list : (list ? [list] : [])).filter(function (m) { return m && (m.name !== undefined); }); }
// Menu closed: displays a long text if it fits, a short text otherwise. fcnTexts(i) returns [long, short]
function setShortRenderer(combo, fcnTexts) {
    var r = new (Java.extend(DefaultListCellRenderer, {
        getListCellRendererComponent: function (list, value, index, isSelected, hasFocus) {
            var c = Java.super(r).getListCellRendererComponent(list, value, index, isSelected, hasFocus);
            if (index < 0) {
                var t = fcnTexts(combo.getSelectedIndex());
                c.setText(((combo.getWidth() == 0) || (c.getFontMetrics(c.getFont()).stringWidth(t[0]) <= combo.getWidth() - px(30))) ? t[0] : t[1]);
            }
            return c;
        }
    }))();
    combo.setRenderer(r);
}
function fillCombo(combo, list, selected) {
    ui.isFilling = true;
    combo.removeAllItems();
    list.forEach(function (m) { combo.addItem('' + m.label); });
    combo.setSelectedIndex(Math.max(0, list.map(function (m) { return m.name; }).indexOf(selected || '')));
    ui.isFilling = false;
}
// Menus displayed below the message box: mode, effort, model (only those available for this program)
// The width is shared between the menus with these weights, whatever the length of their items
function layoutOptions() {
    ui.options.removeAll();
    var n = 0;
    [[ui.mode, 1.1], [ui.effort, 0.8], [ui.model, 1.2]].forEach(function (x) {
        var c = x[0];
        if ((c !== ui.model) && (c.getItemCount() == 0)) {
            return;
        }
        c.setPreferredSize(null);
        var dim = new Dimension(px(10), c.getPreferredSize().height);
        c.setPreferredSize(dim);
        c.setMinimumSize(dim);
        var gbc = new GridBagConstraints();
        gbc.gridx = n++;
        gbc.weightx = x[1];
        gbc.fill = GridBagConstraints.HORIZONTAL;
        gbc.insets = new Insets(0, (gbc.gridx > 0) ? px(4) : 0, 0, 0);
        ui.options.add(c, gbc);
    });
    ui.options.revalidate();
    ui.options.repaint();
}
// Efforts: list = [{name, label}], name '' = default effort of the program. Empty list: no menu
function setEfforts(list, selected) {
    list = toList(list);
    if ((list.length > 0) && selected && !list.some(function (m) { return m.name == selected; })) {
        selected = '';
    }
    ui.efforts = list;
    fillCombo(ui.effort, list, selected);
    if (ui.defaultEffort) {
        showDefault(ui.effort, list, ui.defaultEffort);
    }
    layoutOptions();
}
function effortLabel(name) {
    var labels = {none: 'None', minimal: 'Minimal', low: 'Low', medium: 'Medium', high: 'High', xhigh: 'Extra high', max: 'Maximum', ultra: 'Ultra'};
    return labels[name] || (name.charAt(0).toUpperCase() + name.substring(1));
}
function effortShort(name) { return {xhigh: 'X-high', max: 'Max'}[name] || effortLabel(name); }
function selectEffort() {
    var m = ui.efforts[ui.effort.getSelectedIndex()];
    if (ui.isFilling || !m || (m.name == (conf.effort || ''))) {
        return;
    }
    conf.effort = m.name;
    callMatlab('effort:' + conf.cli + ':' + m.name);
    if ((proc !== null) && backend.setEffort) {
        backend.setEffort(m.name);
        addNote('Effort for the next messages: ' + (m.name ? m.label : 'default effort of ' + conf.label) + '.');
    }
}
// Modes: list = [{name, label, short, tip}], name '' = default mode. Empty list: no menu
function setModes(list, selected) {
    ui.modes = toList(list);
    fillCombo(ui.mode, ui.modes, selected);
    showModeTip();
    layoutOptions();
}
function showModeTip() {
    var m = ui.modes[ui.mode.getSelectedIndex()];
    ui.mode.setToolTipText(m ? ('<html>Mode: <b>' + escapeHtml('' + m.label) + '</b><br>' + escapeHtml('' + m.tip)) : 'Mode');
}
function selectMode() {
    var m = ui.modes[ui.mode.getSelectedIndex()];
    if (ui.isFilling || !m) {
        return;
    }
    showModeTip();
    if (m.name == (conf.mode || '')) {
        return;
    }
    conf.mode = m.name;
    callMatlab('mode:' + conf.cli + ':' + m.name);
    if ((proc !== null) && backend.setMode) {
        backend.setMode(m.name);
        addNote('Mode for the next messages: ' + m.label + '. ' + m.tip + '.');
    }
}
// Mode changed by the program (example: plan approved), only for this conversation
function showMode(name) {
    var i = ui.modes.map(function (m) { return m.name; }).indexOf(name);
    if ((i < 0) || (name == (conf.mode || ''))) {
        return;
    }
    var isPlanApproved = (conf.mode == 'plan');
    conf.mode = name;
    fillCombo(ui.mode, ui.modes, name);
    showModeTip();
    if (isPlanApproved) {
        addNote('Plan approved. Mode for the next messages: ' + ui.modes[i].label + '.');
    }
}
function showError(txt) {
    if (conf.localProvider && /connect|refused|unreachable|11434|1234/i.test(txt)) {
        addNote(txt + '\n\nThe local model is not available: start ' + ((conf.localProvider == 'ollama') ? 'Ollama' : 'LM Studio') +
            ', download a model (example: "ollama pull gpt-oss:20b"), then click on "Try again".', COL.error, [button('Try again', function () { callMatlab('restart'); })]);
        return;
    }
    if (/not logged in|\/login|authenticat|unauthorized|sign in|invalid api key/i.test(txt)) {
        // The program may repeat this message, and then stop
        if (chat.isSignIn) {
            return;
        }
        chat.isSignIn = true;
        addNote(conf.label + ' is not signed in. Sign in with its own window, then come back here.', COL.error,
            [button('Sign in...', function () { callMatlab('signin'); }, true), button('Try again', function () { callMatlab('restart'); })]);
    } else {
        addNote(txt, COL.error);
    }
}


// ===== CLAUDE CODE =====
function claudeBackend() {
    var nReq = 0, nSettings = 0, tools = {}, isText = false, isModePending = false;
    function reply(id, response) {
        writeLine({type: 'control_response', response: {subtype: 'success', request_id: id, response: response}});
    }
    // Ask for the model and the effort applied: names of the default values in the menus
    function askSettings() {
        writeLine({type: 'control_request', request_id: 'settings' + (++nSettings), request: {subtype: 'get_settings'}});
    }
    return {
        start: function () {
            askSettings();
            setReady();
        },
        send: function (txt, files) {
            // Images and PDF in the message (the other files are opened by Claude Code, from their name in the text)
            var content = (files || []).filter(isInline).map(function (f) {
                return {type: (f.kind == 'pdf') ? 'document' : 'image', source: {type: 'base64', media_type: fileMime(f), data: fileBase64(f)}};
            });
            content.push({type: 'text', text: txt});
            writeLine({type: 'user', message: {role: 'user', content: content}});
        },
        interrupt: function () { writeLine({type: 'control_request', request_id: 'bst' + (++nReq), request: {subtype: 'interrupt'}}); },
        // No model: default model of Claude Code
        setModel: function (model) {
            var r = {subtype: 'set_model'};
            if (model) {
                r.model = model;
            }
            writeLine({type: 'control_request', request_id: 'bst' + (++nReq), request: r});
            askSettings();
            return true;
        },
        // No effort: effort configured in Claude Code
        setEffort: function (effort) {
            writeLine({type: 'control_request', request_id: 'bst' + (++nReq), request: {subtype: 'apply_flag_settings', settings: {effortLevel: effort || null}}});
            askSettings();
        },
        // No mode: ask before changes
        setMode: function (mode) {
            isModePending = true;
            writeLine({type: 'control_request', request_id: 'bst' + (++nReq), request: {subtype: 'set_permission_mode', mode: mode || 'default'}});
        },
        receive: function (d) {
            // Ignore the details of the sub-agents, but not their requests for approval
            if (d.parent_tool_use_id) {
                return;
            }
            switch (d.type) {
                case 'system':
                    // Mode changed by Claude Code (example: plan approved), not while the mode selected by the user is applied
                    if (d.permissionMode && !isModePending) {
                        showMode((d.permissionMode == 'default') ? '' : ('' + d.permissionMode));
                    }
                    if (d.subtype == 'init') {
                        chat.sessionId = d.session_id;
                        showModel(d.model);
                        (d.mcp_servers || []).forEach(function (s) {
                            if ((s.name == conf.mcpServer) && (s.status == 'failed')) {
                                addNote('The connection to Brainstorm failed. Select again "Connect to Brainstorm".', COL.error);
                            }
                        });
                    }
                    break;
                case 'stream_event':
                    var e = d.event;
                    if (e.type == 'content_block_start') {
                        isText = (e.content_block.type == 'text');
                        if (isText) {
                            endText();
                        }
                    } else if ((e.type == 'content_block_delta') && (e.delta.type == 'text_delta')) {
                        appendText(e.delta.text);
                    }
                    break;
                case 'assistant':
                    d.message.content.forEach(function (c) {
                        if (c.type == 'text') {
                            if (d.error) {
                                showError(c.text);
                            } else {
                                setText(c.text);
                                endText();
                            }
                        } else if (c.type == 'tool_use') {
                            var label = describeTool(c.name, c.input || {}).step;
                            if (label) {
                                addStep(c.id, label);
                            }
                        }
                    });
                    break;
                case 'user':
                    if (Array.isArray(d.message.content)) {
                        d.message.content.forEach(function (c) {
                            if (c.type == 'tool_result') {
                                endStep(c.tool_use_id, !!c.is_error);
                            }
                        });
                    }
                    break;
                case 'control_request':
                    this.request(d.request_id, d.request);
                    break;
                case 'control_response':
                    // Model and effort applied. Not supported by the old versions: the names are not displayed
                    if (d.response && (('' + d.response.request_id).indexOf('settings') == 0)) {
                        var applied = (d.response.response || {}).applied;
                        if (applied && (d.response.request_id == 'settings' + nSettings)) {
                            showModel(applied.model);
                            if (!conf.effort) {
                                ui.defaultEffort = applied.effort ? ('' + applied.effort) : '';
                                showDefault(ui.effort, ui.efforts, ui.defaultEffort);
                            }
                        }
                        break;
                    }
                    // Example: model not available for this account
                    if (d.response && (d.response.subtype == 'error')) {
                        addNote('Request not accepted by ' + conf.label + ': ' + (d.response.error || 'unknown error'), COL.error);
                    } else if (d.response && d.response.response && d.response.response.model) {
                        showModel(d.response.response.model);
                    }
                    if (d.response && ((d.response.subtype == 'error') || (d.response.response && (d.response.response.mode !== undefined)))) {
                        isModePending = false;
                    }
                    break;
                case 'control_cancel_request':
                    closeCard(d.request_id, 'Request cancelled', COL.soft);
                    break;
                case 'result':
                    if (d.is_error && d.result && (chat.items.length > 0) && (chat.items[chat.items.length - 1].role != 'note')) {
                        showError('' + d.result);
                    } else if (/^error/.test(d.subtype) && d.errors && !chat.isInterrupted) {
                        showError(d.errors.join('\n'));
                    }
                    if (chat.isInterrupted) {
                        chat.isInterrupted = false;
                        addNote('Stopped.');
                    }
                    endTurn();
                    break;
            }
        },
        request: function (id, r) {
            if (r.subtype != 'can_use_tool') {
                writeLine({type: 'control_response', response: {subtype: 'error', request_id: id, error: 'Not supported'}});
                return;
            }
            if ((r.tool_name == 'AskUserQuestion') && r.input.questions) {
                addQuestion(id, r.input.questions.map(function (q) {
                    return {key: q.question, text: q.question, isMulti: q.multiSelect, options: q.options || []};
                }), function (answers) {
                    var input = JSON.parse(JSON.stringify(r.input));
                    input.answers = answers;
                    reply(id, {behavior: 'allow', updatedInput: input});
                });
                return;
            }
            var s = describeTool(r.tool_name, r.input || {});
            s.short = s.step || r.tool_name;
            addApproval(id, s, function (isOk) {
                reply(id, isOk ? {behavior: 'allow', updatedInput: r.input} : {behavior: 'deny', message: 'The user rejected this action. Do not try it again in another way: ask the user what to do.'});
            });
        },
        // Previous messages: read from the file saved by Claude Code
        history: function () {
            var lines = Java.from(Java.type('java.nio.file.Files').readAllLines(new java.io.File(conf.historyFile).toPath(), UTF8));
            lines.forEach(function (l) {
                if (!/"type":"(user|assistant)"/.test(l)) {
                    return;
                }
                var d = JSON.parse(l), c = d.message ? d.message.content : null;
                if (!c || d.isMeta || d.isSidechain || d.isCompactSummary || ((d.type != 'user') && (d.type != 'assistant'))) {
                    return;
                }
                (Array.isArray(c) ? c : [{type: 'text', text: c}]).forEach(function (x) {
                    if ((x.type == 'text') && (d.type == 'user') && !/^\s*(<|\[Request interrupted)/.test(x.text)) {
                        addUser(x.text);
                    } else if ((x.type == 'text') && (d.type == 'assistant')) {
                        setText(x.text);
                        endText();
                    } else if (x.type == 'tool_use') {
                        var label = describeTool(x.name, x.input || {}).step;
                        if (label) {
                            addStep(x.id, label);
                        }
                    } else if (x.type == 'tool_result') {
                        endStep(x.tool_use_id, !!x.is_error);
                    }
                });
            });
        }
    };
}


// ===== CODEX =====
function codexBackend() {
    var nReq = 0, calls = {}, turnId = null, items = {}, efforts = {}, defModel = '', isModelChanged = false;
    function call(method, params, fcn) {
        calls[++nReq] = fcn;
        writeLine({id: nReq, method: method, params: params});
    }
    function reply(id, result) { writeLine({id: id, result: result}); }
    // Local model: Codex would keep its default cloud model, the local model must always be set
    function model() { return conf.model || conf.localModel || ''; }
    // Efforts of the selected model, listed by Codex: [{name, label}]
    function modelEfforts() { return efforts[model() || defModel] || null; }
    // Approvals and sandbox for each mode (see bst_assistant>GetModes)
    function approval() { return {untrusted: 'untrusted', readonly: 'never'}[conf.mode] || 'on-request'; }
    function sandbox() { return (conf.mode == 'readonly') ? {type: 'readOnly'} : {type: 'workspaceWrite', writableRoots: [conf.workDir]}; }
    function cleanCommand(cmd) {
        var m = /^"?[^"]*(?:powershell|pwsh|bash|zsh|cmd)(?:\.exe)?"?\s+(?:-\w+\s+)*(?:-Command|-lc|-c|\/c)\s+([\s\S]*)$/i.exec(cmd || '');
        return m ? m[1].replace(/^(["'])([\s\S]*)\1$/, '$2') : (cmd || '');
    }
    function describe(it) {
        switch (it.type) {
            case 'commandExecution':
                return {step: 'Run a command: ' + cleanCommand(it.command).split('\n')[0].substring(0, 80)};
            case 'fileChange':
                return {step: 'Change ' + (it.changes || []).map(function (c) { return baseName(c.path); }).join(', ')};
            case 'mcpToolCall':
                return describeTool('mcp__' + it.server + '__' + it.tool, it.arguments || {});
            case 'webSearch':
                return {step: 'Search the web: ' + (it.query || '')};
        }
        return {step: ''};
    }
    function showItem(it, isHistory) {
        if ((it.type == 'userMessage') && isHistory) {
            var txt = (it.content || []).filter(function (c) { return c.type == 'text'; }).map(function (c) { return c.text; }).join('\n');
            if (txt && !/^\s*</.test(txt)) {
                addUser(txt);
            }
        } else if (it.type == 'agentMessage') {
            if (it.text) {
                setText(it.text);
            }
            endText();
        } else {
            var label = describe(it).step;
            if (label && !items[it.id]) {
                addStep(it.id, label);
            }
            if (label) {
                endStep(it.id, /failed|declined/.test(it.status));
            }
        }
    }
    function opened(res, err) {
        if (err) {
            // The conversation cannot be opened: start a new one
            if (conf.sessionId) {
                conf.sessionId = '';
                addNote('The previous conversation could not be opened: ' + conf.label + ' does not remember it.', COL.error);
                startThread();
            } else {
                showError(err.message);
            }
            return;
        }
        chat.sessionId = res.thread.id;
        // Default model: the one configured in Codex, if any
        if (res.model && !conf.model) {
            defModel = '' + res.model;
        }
        showModel(res.model || conf.model);
        if (conf.isHistory) {
            (res.thread.turns || []).forEach(function (t) { (t.items || []).forEach(function (it) { showItem(it, true); }); });
            chat.nSent = Math.max(chat.nSent, (res.thread.turns || []).length);
        }
        setReady();
    }
    function startThread() {
        var params = {cwd: conf.workDir, approvalPolicy: approval(), sandbox: (conf.mode == 'readonly') ? 'read-only' : 'workspace-write'};
        if (model()) {
            params.model = model();
        }
        // Local model: Ollama or LM Studio
        if (conf.localProvider) {
            params.modelProvider = conf.localProvider;
        }
        if (conf.sessionId) {
            params.threadId = conf.sessionId;
            call('thread/resume', params, opened);
        } else {
            call('thread/start', params, opened);
        }
    }
    return {
        start: function () {
            call('initialize', {clientInfo: {name: 'brainstorm', title: 'Brainstorm', version: conf.version}}, function () {
                writeLine({method: 'initialized'});
                // Models available for this account. Local model: the list was read from Ollama or LM Studio (model/list returns the cloud models)
                call('model/list', {}, function (res, err) {
                    if (res && Array.isArray(res.data) && !conf.localProvider) {
                        var list = res.data.filter(function (m) { return !m.hidden; });
                        list.forEach(function (m) {
                            var name = '' + (m.model || m.id), def = m.defaultReasoningEffort ? ('' + m.defaultReasoningEffort) : '';
                            if (m.isDefault && !defModel) {
                                defModel = name;
                            }
                            efforts[name] = [{name: '', def: def, label: 'Default effort' + (def ? ' (' + effortLabel(def).toLowerCase() + ')' : '')}].concat((m.supportedReasoningEfforts || []).map(function (e) {
                                return {name: '' + e.reasoningEffort, label: effortLabel('' + e.reasoningEffort)};
                            }));
                        });
                        setModels(list.map(function (m) {
                            var name = '' + (m.model || m.id);
                            return {name: name, label: '' + (m.displayName || name)};
                        }), conf.model);
                        setEfforts(modelEfforts() || [], conf.effort);
                    }
                });
                call('account/read', {}, function (res, err) {
                    // Local model: no account needed
                    if (res && !res.account && res.requiresOpenaiAuth && !conf.localProvider) {
                        showError('Not logged in');
                        return;
                    }
                    startThread();
                });
            });
        },
        send: function (txt, files) {
            // Images: read by Codex from the file (not with a local model, which may not accept images). Other files: from their name in the text
            var input = [{type: 'text', text: txt}].concat((files || []).filter(function (f) { return (f.kind == 'image') && !conf.localProvider; }).map(function (f) {
                return {type: 'localImage', path: f.path};
            }));
            var params = {threadId: chat.sessionId, input: input, approvalPolicy: approval(), sandboxPolicy: sandbox()};
            if (model()) {
                params.model = model();
            } else if (isModelChanged && defModel) {
                params.model = defModel;    // Otherwise, Codex keeps the previous model
            }
            // Effort: only if the model accepts it
            var list = modelEfforts();
            if (conf.effort && list && list.some(function (e) { return e.name == conf.effort; })) {
                params.effort = conf.effort;
            }
            call('turn/start', params, function (res, err) {
                if (err) {
                    showError(err.message);
                    endTurn();
                } else {
                    turnId = res.turn.id;
                }
            });
        },
        interrupt: function () {
            if (turnId) {
                call('turn/interrupt', {threadId: chat.sessionId, turnId: turnId}, function () {});
            }
        },
        // The model, effort and mode are sent with the next message (turn/start), and then kept for the conversation
        setModel: function (name) {
            isModelChanged = true;
            showModel(name || conf.localModel || defModel);
            return true;
        },
        setEffort: function (effort) {},
        setMode: function (mode) {},
        // Efforts of the selected model, or null if not known yet
        listEfforts: function () { return modelEfforts(); },
        receive: function (d) {
            // Answer to a request
            if (!d.method) {
                var fcn = calls[d.id];
                delete calls[d.id];
                if (fcn) {
                    fcn(d.result, d.error);
                }
                return;
            }
            var p = d.params || {}, it = p.item;
            // Ignore the sub-agents, but not their requests for approval
            if ((d.id === undefined) && p.threadId && chat.sessionId && (p.threadId != chat.sessionId)) {
                return;
            }
            if (d.id !== undefined) {
                this.request(d.id, d.method, p);
                return;
            }
            switch (d.method) {
                case 'turn/started':
                    turnId = p.turn.id;
                    break;
                case 'item/agentMessage/delta':
                    appendText(p.delta);
                    break;
                case 'item/started':
                    if (it.type == 'agentMessage') {
                        endText();
                    } else if (describe(it).step) {
                        items[it.id] = it;
                        addStep(it.id, describe(it).step);
                    }
                    break;
                case 'item/completed':
                    showItem(it, false);
                    break;
                case 'serverRequest/resolved':
                    closeCard('codex' + p.requestId, 'Request cancelled', COL.soft);
                    break;
                case 'error':
                    if (!p.willRetry) {
                        showError(p.error.message);
                    }
                    break;
                case 'turn/completed':
                    if ((p.turn.status == 'failed') && p.turn.error && (chat.items[chat.items.length - 1].role != 'note')) {
                        showError(p.turn.error.message);
                    } else if (p.turn.status == 'interrupted') {
                        addNote('Stopped.');
                    }
                    chat.isInterrupted = false;
                    turnId = null;
                    endTurn();
                    break;
            }
        },
        request: function (id, method, p) {
            var key = 'codex' + id, s;
            function decision(isOk) { reply(id, {decision: isOk ? 'accept' : 'decline'}); }
            switch (method) {
                case 'item/commandExecution/requestApproval':
                    addApproval(key, {title: 'Run this command on your computer?', short: 'Run a command', info: p.reason, code: cleanCommand(p.command) || (p.networkApprovalContext ? ('Network access: ' + p.networkApprovalContext.host) : JSON.stringify(p, null, 2))}, decision);
                    break;
                case 'item/fileChange/requestApproval':
                    var changes = (items[p.itemId] && items[p.itemId].changes) || [];
                    addApproval(key, {title: 'Change these files?', short: 'Change ' + changes.map(function (c) { return baseName(c.path); }).join(', '), info: p.reason || (p.grantRoot ? ('Write access to: ' + p.grantRoot) : ''),
                        code: changes.map(function (c) { return c.path + '\n' + (c.diff || ''); }).join('\n\n')}, decision);
                    break;
                case 'mcpServer/elicitation/request':
                    var meta = p._meta || {}, props = (p.requestedSchema && p.requestedSchema.properties) || {};
                    if ((p.mode == 'url') || (Object.keys(props).length > 0)) {
                        addNote('Codex asked for information that cannot be entered here: ' + p.message + '\nUse the Terminal view for this request.', COL.error);
                        reply(id, {action: 'decline', content: null});
                        break;
                    }
                    // Approval of an MCP tool
                    var tool = meta.tool_name || (/tool "([^"]+)"/.exec(p.message || '') || [])[1] || '', args = meta.tool_params;
                    Object.keys(items).forEach(function (k) {
                        if ((items[k].type == 'mcpToolCall') && (items[k].server == p.serverName) && (!tool || (items[k].tool == tool)) && !args) {
                            args = items[k].arguments;
                        }
                    });
                    s = describeTool('mcp__' + p.serverName + '__' + tool, args || {});
                    s.short = s.step;
                    if (!args) {
                        s.info = p.message;
                    }
                    addApproval(key, s, function (isOk) { reply(id, isOk ? {action: 'accept', content: {}} : {action: 'decline', content: null}); });
                    break;
                case 'item/permissions/requestApproval':
                    addApproval(key, {title: 'Give these permissions, for this request only?', short: 'Permissions', info: p.reason, code: JSON.stringify(p.permissions, null, 2)},
                        function (isOk) { reply(id, {permissions: isOk ? p.permissions : {}, scope: 'turn'}); });
                    break;
                case 'item/tool/requestUserInput':
                    addQuestion(key, p.questions.map(function (q) { return {key: q.id, text: q.question, options: q.options || []}; }), function (answers) {
                        var res = {};
                        Object.keys(answers).forEach(function (k) { res[k] = {answers: [answers[k]]}; });
                        reply(id, {answers: res});
                    });
                    break;
                default:
                    writeLine({id: id, error: {code: -32601, message: 'Not supported'}});
            }
        },
        // Previous messages: received when opening the conversation
        history: function () {}
    };
}
// ===== AGENT CLIENT PROTOCOL (Gemini CLI, GitHub Copilot CLI) =====
// JSON-RPC 2.0 over stdio, see https://agentclientprotocol.com (protocol version 1)
// The client does not provide files or terminals: the program uses its own tools, and asks for approval with session/request_permission
function acpBackend() {
    var nReq = 0, calls = {}, perms = {}, canLoad = false, isHttp = false, isImage = false, isLoading = false, modelOpt = null, modelList = null, defModel = '';
    function call(method, params, fcn) {
        calls[++nReq] = fcn;
        writeLine({jsonrpc: '2.0', id: nReq, method: method, params: params});
    }
    function notify(method, params) { writeLine({jsonrpc: '2.0', method: method, params: params}); }
    function reply(id, result) { writeLine({jsonrpc: '2.0', id: id, result: result}); }
    function textOf(c) { return (c && (c.type == 'text') && c.text) ? ('' + c.text) : ''; }
    // Model selection: configOptions with category "model" (stable), or "models" (older versions, unstable)
    function useModels(res) {
        var opts = (res && res.configOptions) || [], list = null, current = '';
        modelOpt = opts.filter(function (o) { return (o.category == 'model') && (o.type == 'select'); })[0] || null;
        if (modelOpt) {
            list = [];
            (modelOpt.options || []).forEach(function (o) {
                (o.options ? o.options : [o]).forEach(function (x) { list.push({name: '' + x.value, label: '' + (x.name || x.value)}); });
            });
            current = '' + modelOpt.currentValue;
        } else if (res && res.models && Array.isArray(res.models.availableModels)) {
            modelList = res.models;
            list = res.models.availableModels.map(function (m) { return {name: '' + m.modelId, label: '' + (m.name || m.modelId)}; });
            current = '' + res.models.currentModelId;
        }
        if (list && list.length) {
            defModel = defModel || current;
            // "Default model" = model selected when the program started
            setModels(list, conf.model || '');
            showModel(current);
            // Model selected by the user, not used by the program (example: conversation continued after a restart)
            if (conf.model && (conf.model != current) && list.some(function (m) { return m.name == conf.model; })) {
                applyModel(conf.model);
            }
        }
    }
    // Returns false if the model cannot be changed during the conversation
    function applyModel(model) {
        var method, params;
        if (modelOpt) {
            method = 'session/set_config_option';
            params = {sessionId: chat.sessionId, configId: modelOpt.id, value: model || defModel};
        } else if (modelList) {
            method = 'session/set_model';
            params = {sessionId: chat.sessionId, modelId: model || defModel};
        } else {
            return false;
        }
        call(method, params, function (res, err) {
            if (err) {
                showError(err.message || ('Error ' + err.code));
            } else {
                showModel(model || defModel);
            }
        });
        return true;
    }
    function opened(res) {
        useModels(res);
        setReady();
    }
    function startSession() {
        var servers = (Array.isArray(conf.acpServers) ? conf.acpServers : (conf.acpServers ? [conf.acpServers] : []));
        // Servers over HTTP: only if supported by the program
        if (!isHttp && servers.some(function (s) { return s.type == 'http'; })) {
            servers = servers.filter(function (s) { return s.type != 'http'; });
            // Compiled version: the Matlab MCP Server is not available, only the terminal can connect to the Brainstorm server
            addNote(conf.label + ' cannot connect to the Brainstorm server in the chat. ' + (conf.isCompiled ?
                'Use the Terminal view (button "Terminal" at the top of the tab): it can connect to the Brainstorm server.' :
                'Use the Terminal view, or select the option "Matlab MCP Server" in "Connect to Brainstorm".'), COL.error);
        }
        var params = {cwd: conf.workDir, mcpServers: servers};
        if (conf.sessionId && canLoad) {
            params.sessionId = conf.sessionId;
            isLoading = true;
            call('session/load', params, function (res, err) {
                isLoading = false;
                if (err) {
                    conf.sessionId = '';
                    addNote('The previous conversation could not be opened: ' + conf.label + ' does not remember it.', COL.error);
                    startSession();
                    return;
                }
                chat.sessionId = conf.sessionId;
                opened(res);
            });
            return;
        }
        if (conf.sessionId) {
            conf.sessionId = '';
            addNote(conf.label + ' does not remember the messages above.');
        }
        call('session/new', {cwd: conf.workDir, mcpServers: servers}, function (res, err) {
            if (err) {
                showError(err.message || ('Error ' + err.code));
                return;
            }
            chat.sessionId = '' + res.sessionId;
            opened(res);
        });
    }
    function cancelPermissions() {
        Object.keys(perms).forEach(function (id) {
            reply(perms[id], {outcome: {outcome: 'cancelled'}});
            closeCard('acp' + id, 'Request cancelled', COL.soft);
        });
        perms = {};
    }
    function endTool(id, status) {
        if ((status == 'completed') || (status == 'failed')) {
            endStep(id, status == 'failed');
        }
    }
    return {
        start: function () {
            call('initialize', {protocolVersion: 1, clientCapabilities: {fs: {readTextFile: false, writeTextFile: false}, terminal: false},
                                clientInfo: {name: 'brainstorm', title: 'Brainstorm', version: conf.version}}, function (res, err) {
                if (err) {
                    showError(err.message || ('Error ' + err.code));
                    return;
                }
                var caps = (res && res.agentCapabilities) || {};
                canLoad = !!caps.loadSession;
                isImage = !!(caps.promptCapabilities && caps.promptCapabilities.image);
                isHttp = !!(caps.mcpCapabilities && caps.mcpCapabilities.http);
                startSession();
            });
        },
        send: function (txt, files) {
            // Images: only if the program accepts them. Other files: from their name in the text
            var prompt = [{type: 'text', text: txt}].concat((files || []).filter(function (f) { return isImage && (f.kind == 'image') && isInline(f); }).map(function (f) {
                return {type: 'image', mimeType: fileMime(f), data: fileBase64(f)};
            }));
            call('session/prompt', {sessionId: chat.sessionId, prompt: prompt}, function (res, err) {
                cancelPermissions();
                if (err) {
                    showError(err.message || ('Error ' + err.code));
                } else if (res.stopReason == 'cancelled') {
                    addNote('Stopped.');
                } else if (res.stopReason == 'refusal') {
                    addNote(conf.label + ' refused to answer.', COL.error);
                } else if ((res.stopReason == 'max_tokens') || (res.stopReason == 'max_turn_requests')) {
                    addNote('The answer is incomplete: limit reached (' + res.stopReason + ').', COL.error);
                }
                chat.isInterrupted = false;
                endTurn();
            });
        },
        interrupt: function () {
            cancelPermissions();
            notify('session/cancel', {sessionId: chat.sessionId});
        },
        // Returns false if the model cannot be changed during the conversation: the program is restarted with the new model
        setModel: function (model) { return applyModel(model); },
        receive: function (d) {
            // Answer to a request
            if (!d.method) {
                var fcn = calls[d.id];
                delete calls[d.id];
                if (fcn) {
                    fcn(d.result, d.error);
                }
                return;
            }
            if (d.id !== undefined) {
                this.request(d.id, d.method, d.params || {});
                return;
            }
            var p = d.params || {}, u = p.update || {};
            if ((d.method != 'session/update') || (p.sessionId && chat.sessionId && (p.sessionId != chat.sessionId) && !isLoading)) {
                return;
            }
            // Previous messages, sent when continuing the conversation: displayed only if the chat is empty
            if (isLoading && !conf.isHistory) {
                return;
            }
            switch (u.sessionUpdate) {
                case 'user_message_chunk':
                    if (isLoading && textOf(u.content)) {
                        endText();
                        addUser(textOf(u.content));
                    }
                    break;
                case 'agent_message_chunk':
                    appendText(textOf(u.content));
                    break;
                case 'agent_thought_chunk':
                    setAction('Thinking');
                    break;
                case 'tool_call':
                    addStep(u.toolCallId, '' + (u.title || u.kind || 'Action'));
                    endTool(u.toolCallId, u.status);
                    break;
                case 'tool_call_update':
                    endTool(u.toolCallId, u.status);
                    break;
                case 'config_option_update':
                    useModels({configOptions: u.configOptions});
                    break;
            }
            if (isLoading) {
                endText();
            }
        },
        request: function (id, method, p) {
            switch (method) {
                case 'session/request_permission':
                    var tc = p.toolCall || {}, opts = p.options || [], title = '' + (tc.title || tc.kind || 'this action'), code = '';
                    (tc.content || []).forEach(function (c) {
                        if (c.type == 'diff') {
                            code += c.path + '\n' + ('' + (c.oldText || '')).split('\n').map(function (l) { return '- ' + l; }).join('\n') + '\n' +
                                    ('' + (c.newText || '')).split('\n').map(function (l) { return '+ ' + l; }).join('\n') + '\n';
                        } else if ((c.type == 'content') && textOf(c.content)) {
                            code += textOf(c.content) + '\n';
                        }
                    });
                    if (!code && tc.rawInput) {
                        code = (typeof tc.rawInput == 'string') ? tc.rawInput : JSON.stringify(tc.rawInput, null, 2);
                    }
                    // Approve once or reject once: the user decides for each action
                    var pick = function (kinds) {
                        for (var k = 0; k < kinds.length; k++) {
                            var o = opts.filter(function (x) { return x.kind == kinds[k]; })[0];
                            if (o) {
                                return o.optionId;
                            }
                        }
                        return null;
                    };
                    perms[id] = id;
                    addApproval('acp' + id, {title: 'Allow: ' + title + '?', short: title, code: code.trim()}, function (isOk) {
                        delete perms[id];
                        var optionId = isOk ? pick(['allow_once', 'allow_always']) : pick(['reject_once', 'reject_always']);
                        reply(id, optionId ? {outcome: {outcome: 'selected', optionId: optionId}} : {outcome: {outcome: 'cancelled'}});
                    });
                    break;
                default:
                    writeLine({jsonrpc: '2.0', id: id, error: {code: -32601, message: 'Not supported'}});
            }
        },
        history: function () {}
    };
}
function setReady() {
    chat.isReady = true;
    if (!chat.busy && (chat.queue.length > 0)) {
        startTurn(chat.queue.shift());
    }
}


// ===== PROCESS =====
// Written by a separate thread: do not block the interface if the program is not reading
function writeLine(obj) {
    var str = JSON.stringify(obj) + '\n', out = proc ? proc.getOutputStream() : null;
    if (out !== null) {
        writer.submit(new (Java.extend(Java.type('java.lang.Runnable'), {run: function () {
            try {
                out.write(new JavaString(str).getBytes(UTF8));
                out.flush();
            } catch (e) {}   // Process stopped: reported by readLines
        }}))());
    }
}
function readLines(stream, fcnLine, fcnEnd) {
    var thread = new JavaThread(function () {
        try {
            var reader = new java.io.BufferedReader(new java.io.InputStreamReader(stream, UTF8)), line = null;
            while ((line = reader.readLine()) !== null) {
                fcnLine(line);
            }
        } catch (e) {}
        fcnEnd();
    });
    thread.setDaemon(true);
    thread.start();
}
function receiveLine(line) {
    var d = null;
    try {
        d = JSON.parse(line);
    } catch (e) {
        return;    // Not a message
    }
    try {
        backend.receive(d);
    } catch (e) {
        java.lang.System.err.println('BST> Assistant: ' + e + ' ' + (e.stack || ''));
    }
}


// ===== INTERFACE =====
// Returns a JPanel
function create(fontSize) {
    return safe(function () {
        return onSwing(function () {
            ui.size = fontSize;
            // Messages
            ui.column = new (Java.extend(JPanel, Scrollable, {
                getScrollableTracksViewportWidth:  function () { return true; },
                getScrollableTracksViewportHeight: function () { return false; },
                getPreferredScrollableViewportSize: function () { return new Dimension(px(300), px(400)); },
                getScrollableUnitIncrement:  function (r, o, d) { return px(24); },
                getScrollableBlockIncrement: function (r, o, d) { return Math.max(px(24), r.height - px(40)); }
            }))(boxLayout);
            ui.column.putClientProperty('kind', 'column');
            ui.column.putClientProperty('gap', px(10));
            ui.column.setBackground(COL.back);
            ui.column.setBorder(BorderFactory.createEmptyBorder(px(8), px(8), px(8), px(8)));
            ui.scroll = new JScrollPane(ui.column, ScrollPolicy.VERTICAL_SCROLLBAR_ALWAYS, ScrollPolicy.HORIZONTAL_SCROLLBAR_NEVER);
            flatScroll(ui.scroll);
            ui.scroll.getViewport().setBackground(COL.back);
            // Connection to Brainstorm
            ui.banner = box('column', 6, COL.over, null, 9);
            // Input
            ui.input = new (Java.extend(JTextArea, {
                paintComponent: function (g) {
                    Java.super(ui.input).paintComponent(g);
                    if (ui.input.getDocument().getLength() == 0) {
                        g.setRenderingHint(RenderingHints.KEY_TEXT_ANTIALIASING, RenderingHints.VALUE_TEXT_ANTIALIAS_ON);
                        g.setColor(COL.soft);
                        g.setFont(ui.input.getFont());
                        g.drawString('Type a message', ui.input.getInsets().left + 2, ui.input.getInsets().top + g.getFontMetrics().getAscent());
                    }
                }
            }))(2, 10);
            ui.input.setFont(font());
            ui.input.setLineWrap(true);
            ui.input.setWrapStyleWord(true);
            ui.input.setMargin(new Insets(px(4), px(4), px(4), px(4)));
            ui.input.setToolTipText('<html>Type your message here.<br><b>Enter</b>: send &nbsp; <b>Shift+Enter</b>: new line');
            ui.input.addKeyListener(new (Java.extend(Java.type('java.awt.event.KeyAdapter'), {
                keyPressed: function (ev) {
                    // Paste an image or files: attached to the message
                    if ((ev.getKeyCode() == KeyEvent.VK_V) && (ev.isControlDown() || ev.isMetaDown()) && (proc !== null) && pasteClipboard()) {
                        ev.consume();
                    } else if (ev.getKeyCode() == KeyEvent.VK_ENTER) {
                        ev.consume();
                        if (ev.isShiftDown()) {
                            ui.input.replaceSelection('\n');
                        } else {
                            sendInput();
                        }
                    }
                }
            }))());
            ui.input.setForeground(COL.text);
            ui.input.setOpaque(false);
            var scrollInput = new JScrollPane(ui.input);
            flatScroll(scrollInput);
            scrollInput.setOpaque(false);
            scrollInput.getViewport().setOpaque(false);
            ui.button = button('Send', function () {
                if (chat.busy) {
                    chat.isInterrupted = true;
                    chat.queue = [];
                    backend.interrupt();
                    setAction('Stopping');
                } else {
                    sendInput();
                }
            }, true);
            // Attach files
            var attachButton = button('Attach', function () { if (proc !== null) { chooseFiles(); } }, 'plain');
            attachButton.setForeground(COL.soft);
            attachButton.setBorder(BorderFactory.createEmptyBorder(px(5), px(6), px(5), px(6)));
            attachButton.setToolTipText('<html><b>Attach files</b> to the next message: images, PDF, scripts, data...<br>' +
                                        'Also possible: paste an image with Ctrl+V, or drop files on the chat');
            ui.attach = new JPanel(new java.awt.GridLayout(0, 1));
            ui.attach.setVisible(false);
            addDropTarget(ui.input, true);
            addDropTarget(ui.column, false);
            addDropTarget(ui.scroll.getViewport(), false);
            ui.status = new JLabel(' ');
            ui.status.setFont(font(Font.PLAIN, -1));
            ui.status.setForeground(COL.soft);
            // Menu of models
            ui.model = new JComboBox();
            ui.model.setFont(font(Font.PLAIN, -1));
            ui.model.setFocusable(false);
            ui.model.setToolTipText('Model used by the assistant');
            setShortRenderer(ui.model, function (i) { var m = ui.models[i]; return m ? ['' + m.label, m.def ? modelName(m.def) : ('' + m.label)] : ['', '']; });
            ui.model.addActionListener(function (ev) { selectModel(); });
            // Menu of efforts
            ui.effort = new JComboBox();
            ui.effort.setFont(font(Font.PLAIN, -1));
            ui.effort.setFocusable(false);
            ui.effort.setToolTipText('<html>Effort: how much the model thinks before answering.<br>Higher: better for complex tasks, but slower and uses more of your plan');
            setShortRenderer(ui.effort, function (i) { var m = ui.efforts[i]; return !m ? ['', ''] : (m.name ? ['Effort: ' + effortLabel(m.name).toLowerCase(), effortShort(m.name)] : (m.def ? ['Effort: ' + effortLabel(m.def).toLowerCase() + ' (default)', effortShort(m.def)] : ['Default effort', 'Effort'])); });
            ui.effort.addActionListener(function (ev) { selectEffort(); });
            // Menu of modes
            ui.mode = new JComboBox();
            ui.mode.setFont(font(Font.PLAIN, -1));
            ui.mode.setFocusable(false);
            setShortRenderer(ui.mode, function (i) { var m = ui.modes[i]; return m ? ['' + m.label, '' + m.short] : ['', '']; });
            ui.mode.addActionListener(function (ev) { selectMode(); });
            [ui.model, ui.effort, ui.mode].forEach(flatMenu);
            ui.options = new JPanel(new GridBagLayout());
            ui.options.setOpaque(false);
            ui.options.add(ui.model);
            // Message box: text, then the buttons. The border is blue when the keyboard is active in the box
            var composer = null;
            composer = new (Java.extend(JPanel, {
                paintComponent: function (g) { paintRound(g, composer, COL.back, ui.input.hasFocus() ? COL.accent : COL.line, 16); }
            }))(new BorderLayout(0, px(2)));
            composer.setOpaque(false);
            composer.setBorder(BorderFactory.createEmptyBorder(px(5), px(6), px(6), px(6)));
            ui.input.addFocusListener(new (Java.extend(Java.type('java.awt.event.FocusAdapter'), {
                focusGained: function (ev) { composer.repaint(); },
                focusLost:   function (ev) { composer.repaint(); }
            }))());
            var actions = new JPanel(new BorderLayout());
            actions.setOpaque(false);
            actions.add(attachButton, BorderLayout.WEST);
            actions.add(ui.button, BorderLayout.EAST);
            composer.add(ui.attach, BorderLayout.NORTH);
            composer.add(scrollInput, BorderLayout.CENTER);
            composer.add(actions, BorderLayout.SOUTH);
            ui.attach.setOpaque(false);
            var bottom = new JPanel(new BorderLayout(0, px(3)));
            bottom.setBackground(COL.back);
            bottom.setBorder(BorderFactory.createEmptyBorder(px(2), px(7), px(5), px(7)));
            bottom.add(ui.status, BorderLayout.NORTH);
            bottom.add(composer, BorderLayout.CENTER);
            bottom.add(ui.options, BorderLayout.SOUTH);
            ui.root = new JPanel(new BorderLayout());
            ui.root.setBackground(COL.back);
            ui.root.add(ui.banner, BorderLayout.NORTH);
            ui.root.add(ui.scroll, BorderLayout.CENTER);
            ui.root.add(bottom, BorderLayout.SOUTH);
            // The banner needs to be resized with the panel
            ui.root.addComponentListener(new (Java.extend(Java.type('java.awt.event.ComponentAdapter'), {
                componentResized: function (ev) { resizeBanner(); ui.column.revalidate(); }
            }))());
            // Display the text received and the current action
            var timer = new SwingTimer(100, function (ev) {
                renderText();
                if (chat.busy) {
                    updateStatus();
                }
            });
            timer.start();
            ui.timer = timer;
            return ui.root;
        });
    });
}
function sendInput() {
    if (proc !== null) {
        var txt = ui.input.getText();
        ui.input.setText('');
        sendMessage(txt);
    }
}
function resizeBanner() {
    if (ui.banner.isVisible() && (ui.root.getWidth() > 0)) {
        ui.banner.setPreferredSize(new Dimension(10, boxHeight(ui.banner, ui.root.getWidth())));
        ui.banner.revalidate();
    }
}
// Propose to connect the assistant to Brainstorm: '1' if it is already connected, '0' otherwise
function setConnection(isConnected) {
    return safe(function () {
        return onSwing(function () {
            ui.banner.removeAll();
            isConnected = (isConnected == '1');
            if (!isConnected) {
                ui.banner.add(textPane('Not connected: the assistant only answers and writes scripts.', COL.soft));
                var b = button('Connect to Brainstorm', function () { callMatlab('connect'); });
                b.setToolTipText('<html>Let the assistant look at your data and run code in this session.<br>You approve each execution.');
                ui.banner.add(row([b]));
            }
            ui.banner.setVisible(!isConnected);
            resizeBanner();
            return '';
        });
    });
}
function showWelcome() {
    var p = box('column', 7, null, null, 2), title = htmlPane('<b>How can I help?</b>');
    title.setFont(font(Font.PLAIN, 4));
    p.add(title);
    [['Import recordings', 'How do I import my recordings in Brainstorm?'], ['Compute sources', 'Which steps should I follow to compute the sources of my recordings?'],
     ['Look at my protocol', 'What is in my current protocol?']].forEach(function (q) {
        var b = button('<html><b>' + q[0] + '</b>', function () { sendMessage(q[1]); });
        b.setHorizontalAlignment(2);    // SwingConstants.LEFT
        b.setToolTipText(q[1]);
        b.setBorder(BorderFactory.createEmptyBorder(px(8), px(11), px(8), px(11)));
        p.add(b);
    });
    p.add(textPane('Your messages and the files read by the assistant are sent to the provider of ' + conf.label + ': check that this is allowed for your data.', COL.soft));
    var item = addItem(p, 'welcome', '');
    refresh(true);
}
function clearChat() {
    ui.column.removeAll();
    chat.items = [];
    chat.text = null;
    chat.steps = null;
    chat.cards = {};
    chat.queue = [];
    chat.sessionId = '';
    chat.nSent = 0;
    chat.files = [];
    showAttachments();
}


// ===== FUNCTIONS CALLED FROM MATLAB =====
// Start the program, and continue the conversation that is displayed
//  - cmdLine : Program and arguments, one per line
//  - workDir, addPath, addEnv, jButtonExit : See bst_terminal.js
//  - jButtonAction : JButton clicked to call panel_assistant>ChatAction
//  - strConf : JSON structure {cli, protocol, label, version, sessionId, isResume, isHistory, historyFile, mcpServer, localProvider, localModel, acpServers, isCompiled, model, models=[{name, label}],
//              effort, efforts=[{name, label}], mode, modes=[{name, label, short, tip}], clis=[{name, label}]}
function launch(cmdLine, workDir, addPath, addEnv, jButtonExit, jButtonAction, strConf) {
    return safe(function () {
        var builder = new java.lang.ProcessBuilder(Java.to(cmdLine.split('\n'), 'java.lang.String[]'));
        builder.directory(new java.io.File(workDir));
        // Environment variables
        var env = builder.environment(), pathKey = 'PATH', keys = env.keySet().toArray();
        for (var i = 0; i < keys.length; i++) {
            if (keys[i].toUpperCase() == 'PATH') {
                pathKey = keys[i];
            }
        }
        env.put(pathKey, addPath + java.io.File.pathSeparator + (env.get(pathKey) || ''));
        addEnv.split('\n').forEach(function (line) {
            var iEqual = line.indexOf('=');
            if (iEqual > 0) {
                env.put(line.substring(0, iEqual), line.substring(iEqual + 1));
            }
        });
        // If Matlab was started by Claude Code: do not consider this as a nested session
        env.remove('CLAUDECODE');
        env.remove('CLAUDE_CODE_ENTRYPOINT');
        var p = builder.start();
        onSwing(function () {
            var myGen = ++gen;
            conf = JSON.parse(strConf);
            conf.workDir = '' + workDir;
            jExit = jButtonExit;
            jAction = jButtonAction;
            proc = p;
            errTail = '';
            writer = java.util.concurrent.Executors.newSingleThreadExecutor(function (r) {
                var t = new JavaThread(r);
                t.setDaemon(true);
                return t;
            });
            backend = (conf.protocol == 'acp') ? acpBackend() : ((conf.protocol == 'codex') ? codexBackend() : claudeBackend());
            ui.defaultModel = '';
            ui.defaultEffort = '';
            setModels(conf.models, conf.model);
            setModes(conf.modes, conf.mode);
            setEfforts(conf.efforts, conf.effort);
            showModel(conf.model);
            chat.busy = false;
            chat.isReady = false;
            chat.isInterrupted = false;
            chat.isSignIn = false;
            if (conf.isHistory) {
                clearChat();
            }
            chat.sessionId = conf.sessionId;
            if (!conf.isResume && (chat.nSent > 0)) {
                addNote(conf.label + ' does not remember the messages above.');
                chat.nSent = 0;
            }
            if (conf.isHistory && conf.historyFile) {
                try {
                    backend.history();
                } catch (e) {
                    addNote('The previous messages cannot be displayed, but the assistant remembers them.');
                }
                chat.steps = null;
                chat.nSent = chat.items.length;
            }
            if ((chat.items.length == 0) && !conf.isHistory) {
                showWelcome();
            }
            readLines(p.getInputStream(), function (line) {
                SwingUtils.invokeLater(function () { if (gen == myGen) { receiveLine(line); } });
            }, function () {
                SwingUtils.invokeLater(function () { if (gen == myGen) { processEnded(); } });
            });
            readLines(p.getErrorStream(), function (line) {
                SwingUtils.invokeLater(function () { if (gen == myGen) { errTail = (errTail + '\n' + line.replace(/\u001b\[[0-9;]*m/g, '')).slice(-500); } });
            }, function () {});
            backend.start();
            updateStatus();
            ui.input.requestFocusInWindow();
        });
        return '';
    });
}
// The program stopped, but not at the request of the user
function processEnded() {
    var p = proc;
    proc = null;
    closeCards();
    endText();
    chat.busy = false;
    if (!chat.isSignIn) {
        addNote(conf.label + ' stopped.' + errTail, COL.error, [button('Restart', function () { callMatlab('restart'); })]);
    }
    updateStatus();
    jExit.doClick(0);
}
function isRunning() {
    return ((proc !== null) && proc.isAlive()) ? '1' : '0';
}

// Stop the program. The messages stay displayed. Not called from the Swing thread
function stop() {
    return safe(function () {
        var p = null;
        onSwing(function () {
            p = proc;
            // Do not let the program finish its current work
            if ((p !== null) && chat.busy) {
                backend.interrupt();
            }
            proc = null;
            gen++;
            closeCards();
            endText();
            chat.busy = false;
            updateStatus();
        });
        if (p !== null) {
            // End of the messages: the program saves the conversation and stops its own child processes
            writer.submit(new (Java.extend(Java.type('java.lang.Runnable'), {run: function () { try { p.getOutputStream().close(); } catch (e) {} }}))());
            writer.shutdown();
            if (!p.waitFor(5, java.util.concurrent.TimeUnit.SECONDS)) {
                p.destroyForcibly();
            }
        }
        return '';
    });
}
// Information needed to continue the conversation later
function getState() {
    return safe(function () { return onSwing(function () { return JSON.stringify({sessionId: chat.sessionId, nSent: chat.nSent, busy: chat.busy}); }); });
}
// Text of the conversation
function getText() {
    return safe(function () {
        return onSwing(function () { renderText(); return chat.items.map(function (it) { return '[' + it.role + '] ' + it.text; }).join('\n') + '\n[status] ' + ui.status.getText(); });
    });
}
// Stop the display timer
function dispose() {
    return safe(function () { return onSwing(function () { ui.timer.stop(); return ''; }); });
}
