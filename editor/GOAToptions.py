#!/usr/bin/env python3
"""
GOAT options editor, an actor for the GOAToptions.dat input file of the
GOAT grid generator and the SOoptions.dat input file of its shapeopt shape
optimization program, in the manner of the B2 input file editor of
SOLPS-GUI.

GOAT (mod_inputfileparser) reads the lines of the options files as::

    'key'                      'value'      # comment

where the key is between the first two single quotes and the value is
between the last two. Keys are case-sensitive, ``#`` starts a comment
anywhere on the line and only the first occurrence of a key is used.

The editor shows the description, type and default of a switch in its
tooltip, created from Documentation/switches.tex and the sources of GOAT
(see create_goat_tooltips.py). Files named SOoptions*.dat have
the switches of shapeopt, other files those of GOAT. The editor highlights:

- switches of the file in dark blue,
- switches that are repeated: the first one, used by GOAT, in green and
  the following ones, ignored by GOAT, in red,
- keys that are not read from the file in orange, e.g. options of the old
  MATLAB version, misspelled switches or switches of the other file,
- comments in dark green.

The Add menu inserts a switch with its default value or moves the cursor to
the switch if it is already set. F2 fills an empty file with the stencil
GOAToptions.dat.stencil or ../baserun/GOAToptions.dat of the run directory,
otherwise with the defaults of all switches. F5 refreshes the highlighting.

Standalone use::

    python3 GOAToptions.py [path/to/GOAToptions.dat or SOoptions.dat]
"""

import difflib
import logging
import os
from collections import Counter, namedtuple

from PySide6.QtCore import (QEvent, QSize, Qt, QTimer, Property, Signal,
                            Slot)
from PySide6.QtGui import (QAction, QColor, QFont, QKeySequence,
                           QSyntaxHighlighter, QTextCharFormat, QTextCursor)
from PySide6.QtWidgets import (QFileDialog, QLabel, QMenu, QMessageBox,
                               QPlainTextEdit, QToolBar, QToolButton,
                               QToolTip, QVBoxLayout, QWidget)

import goat_tooltips

GOAT_OPTIONS_FILE = 'GOAToptions.dat'
KEY_COLUMN = 36  # Values start at this column as in the GOAT examples

# Switches of an options file: file name, program that reads it, tooltips
# of its switches and the first line of the defaults
SwitchSet = namedtuple('SwitchSet', 'file program tooltips header')
GOAT_SWITCHES = SwitchSet(GOAT_OPTIONS_FILE, 'GOAT', goat_tooltips.tooltips,
                          'VERSION 1.00.00')
SO_SWITCHES = SwitchSet('SOoptions.dat', 'shapeopt',
                        getattr(goat_tooltips, 'so_tooltips', {}), None)
SWITCH_SETS = (GOAT_SWITCHES, SO_SWITCHES)


def switches_for(path):
    """Returns the switch set of an options file: shapeopt for
    SOoptions*.dat, which shapeopt reads as ./SOoptions.dat, else GOAT.
    """
    name = os.path.basename(path or '').lower()
    return SO_SWITCHES if name.startswith('sooptions') else GOAT_SWITCHES


# Key-value pair of a line with the [start, end) spans including the quotes
Pair = namedtuple('Pair', 'key key_start key_end value value_start value_end')


def parse_line(text):
    """Parses a line of GOAToptions.dat with the rules of GOAT.

    :param text(str): line of the options file
    :return: (Pair or None, start of the comment or -1)
    """
    comment = text.find('#')
    code = text if comment < 0 else text[:comment]
    quotes = [i for i, c in enumerate(code) if c == "'"]
    if len(quotes) < 4:
        return None, comment
    return Pair(code[quotes[0] + 1:quotes[1]], quotes[0], quotes[1] + 1,
                code[quotes[-2] + 1:quotes[-1]], quotes[-2],
                quotes[-1] + 1), comment


def read_text(path):
    """Returns the text and the encoding of a file: UTF-8 if it decodes,
    otherwise Latin-1, so that the file is written back unchanged.
    """
    try:
        with open(path, encoding='utf-8') as f:
            return f.read(), 'utf-8'
    except UnicodeDecodeError:
        with open(path, encoding='latin1') as f:
            return f.read(), 'latin1'


def ascii_comment(text):
    """Text of a comment of the defaults in plain ASCII."""
    return text.replace('\u2013', '-').encode('ascii', 'replace').decode()


def option_line(key, value):
    """Returns the line 'key'   'value' with the value at KEY_COLUMN."""
    quoted_key = "'" + key + "'"
    return quoted_key.ljust(max(KEY_COLUMN, len(quoted_key) + 1)) \
        + "'" + value + "'"


def defaults_text(switches=GOAT_SWITCHES):
    """Returns the options file with the defaults of all switches in the
    order of the documentation with sections and groups as comments.
    """
    lines = [switches.header] if switches.header else []
    rule = '#' + '=' * 73 + '#'
    section = group = None
    for key, (s, g, _type, _default, value, _description) in \
            switches.tooltips.items():
        if s != section:
            section, group = s, None
            title = '# ' + ascii_comment(section)
            lines += ['', rule, title, rule] if lines else [rule, title, rule]
        if g != group:
            group = g
            if g:
                lines += ['# ' + ascii_comment(g)]
        lines.append(option_line(key, value))
    return '\n'.join(lines) + '\n'


def tooltip_html(key, tooltips=goat_tooltips.tooltips):
    """Returns the rich text tooltip of a switch."""
    section, group, switch_type, default, _value, description = \
        tooltips[key]
    category = section + (' › ' + group if group else '')
    return ('<p style="white-space:pre"><font color=blue><b>' + key
            + '</b></font><br/>Category: <b>' + category
            + '</b><br/>Type: <b>' + switch_type
            + '</b>, Default: <b>' + default + '</b></p>'
            + '<p>' + description.replace('\n', '<br/>') + '</p>')


def suggestions(key, tooltips=goat_tooltips.tooltips, limit=3):
    """Switches that are similar to a key that is not read."""
    lower = {k.lower(): k for k in tooltips}
    if key.lower() in lower:
        return [lower[key.lower()]]
    return difflib.get_close_matches(key, list(tooltips), n=limit,
                                     cutoff=0.8)


class GOATHighlighter(QSyntaxHighlighter):
    """Highlights the keys of an options file by the rules of GOAT and the
    switch set of the file. Repeated keys are found from the whole
    document, which is rescanned when the text is changed.
    """

    def __init__(self, document):
        super(GOATHighlighter, self).__init__(document)
        self.keyword = self.format(Qt.darkBlue, bold=True)
        self.first = self.format(Qt.darkGreen, bold=True)
        self.ignored = self.format(Qt.red, bold=True)
        self.unknown = self.format(QColor('darkorange'), bold=True, italic=True)
        self.comment = self.format(Qt.darkGreen)
        self.comment.setFontItalic(True)
        self.text = None
        self.first_block = {}  # key: first block number
        self.repeated = set()
        self.keys = Counter()
        self.switches = GOAT_SWITCHES

    def set_switches(self, switches):
        """Highlights the switches of another options file."""
        if switches is not self.switches:
            self.switches = switches
            self.text = None
            self.rehighlight()

    @staticmethod
    def format(color, bold=False, italic=False):
        text_format = QTextCharFormat()
        text_format.setForeground(color)
        if bold:
            text_format.setFontWeight(QFont.Bold)
        text_format.setFontItalic(italic)
        return text_format

    def scan(self):
        """Finds the keys of the document and the block of the first
        occurrence. Rehighlights later if repeated keys have changed.
        """
        text = self.document().toPlainText()
        if text == self.text:
            return
        self.text = text
        old = (dict(self.first_block), set(self.repeated))
        self.keys = Counter()
        self.first_block = {}
        for number, line in enumerate(text.split('\n')):
            pair, _comment = parse_line(line)
            if pair:
                self.keys[pair.key] += 1
                self.first_block.setdefault(pair.key, number)
        self.repeated = {k for k, n in self.keys.items() if n > 1}
        if self.repeated != old[1] or any(
                self.first_block.get(k) != old[0].get(k)
                for k in self.repeated | old[1]):
            QTimer.singleShot(0, self.rehighlight)

    def key_format(self, key, block_number):
        if key in self.repeated:
            if self.first_block[key] < block_number:
                return self.ignored
            return self.first
        if key in self.switches.tooltips:
            return self.keyword
        return self.unknown

    def highlightBlock(self, text):
        self.scan()
        pair, comment = parse_line(text)
        if comment >= 0:
            self.setFormat(comment, len(text) - comment, self.comment)
        if pair:
            self.setFormat(pair.key_start, pair.key_end - pair.key_start,
                           self.key_format(pair.key,
                                           self.currentBlock().blockNumber()))

    def summary(self):
        """Counts of switches, unknown keys and ignored repeated keys."""
        self.scan()
        tooltips = self.switches.tooltips
        unknown = sorted(k for k in self.keys if k not in tooltips)
        ignored = sum(self.keys[k] - 1 for k in self.repeated)
        switches = sum(1 for k in self.keys if k in tooltips)
        return switches, unknown, sorted(self.repeated), ignored


class GOATPlainTextEdit(QPlainTextEdit):
    """Plain text editor of an options file that shows the tooltip of the
    switch of the line under the mouse pointer.
    """

    def __init__(self, parent=None):
        super(GOATPlainTextEdit, self).__init__(parent)
        font = QFont()
        font.setFamily('Monospace')
        font.setPixelSize(12)
        self.setFont(font)
        self.setLineWrapMode(QPlainTextEdit.NoWrap)
        self.highlighter = GOATHighlighter(self.document())

    def tooltip_at(self, position):
        """Returns the tooltip for the key-value pair at position."""
        cursor = self.cursorForPosition(position)
        block = cursor.block()
        pair, _comment = parse_line(block.text())
        column = cursor.positionInBlock()
        if not pair or not pair.key_start <= column <= pair.value_end:
            return ''
        key = pair.key
        highlighter = self.highlighter
        highlighter.scan()
        notes = []
        if key in highlighter.repeated:
            first = highlighter.first_block[key]
            if first < block.blockNumber():
                notes.append('<font color=red><b>Ignored</b>: GOAT uses the '
                             'first %s on line %d.</font>' % (key, first + 1))
            else:
                notes.append('<font color=darkgreen>Used by GOAT, the '
                             'following %s are ignored.</font>' % key)
        switches = highlighter.switches
        if key in switches.tooltips:
            return '<br/>'.join(notes + [tooltip_html(key,
                                                      switches.tooltips)])
        other = next((s for s in SWITCH_SETS
                      if s is not switches and key in s.tooltips), None)
        if other:
            notes.append('<font color=darkorange><b>%s</b> is a switch of '
                         '%s (%s) and is ignored in %s.</font>'
                         % (key, other.file, other.program, switches.file))
            return '<br/>'.join(notes + [tooltip_html(key, other.tooltips)])
        tooltip = '<b>%s</b> is not a %s switch of %s and is ignored.' \
            % (key, switches.program, switches.file)
        similar = suggestions(key, switches.tooltips)
        if similar:
            tooltip += '<br/>Did you mean <b>%s</b>?' % '</b> or <b>'.join(
                similar)
        return '<br/>'.join(notes + [tooltip])

    def event(self, event):
        if event.type() == QEvent.ToolTip:
            tooltip = self.tooltip_at(event.pos())
            if tooltip:
                QToolTip.showText(event.globalPos(), tooltip, self)
            else:
                QToolTip.hideText()
            return True
        return super(GOATPlainTextEdit, self).event(event)

    def setPlainText(self, text):
        super(GOATPlainTextEdit, self).setPlainText(text)
        self.document().setModified(False)

    def find_key(self, key):
        """Returns the block of the first line that sets key or None."""
        block = self.document().firstBlock()
        while block.isValid():
            pair, _comment = parse_line(block.text())
            if pair and pair.key == key:
                return block
            block = block.next()
        return None

    @Slot(str, str)
    def insert_option(self, key, value):
        """Moves the cursor to the value of key if it is set already,
        otherwise inserts the key with the value before the current line.
        """
        if self.isReadOnly():
            return
        block = self.find_key(key)
        cursor = self.textCursor()
        if block is not None:
            pair, _comment = parse_line(block.text())
            cursor.setPosition(block.position() + pair.value_start + 1)
            cursor.setPosition(block.position() + pair.value_end - 1,
                               QTextCursor.KeepAnchor)
        else:
            cursor.movePosition(QTextCursor.StartOfBlock)
            cursor.insertText(option_line(key, value) + '\n')
            cursor.movePosition(QTextCursor.PreviousBlock)
            cursor.movePosition(QTextCursor.EndOfBlock)
            cursor.movePosition(QTextCursor.Left)
            cursor.movePosition(QTextCursor.Left, QTextCursor.KeepAnchor,
                                len(value))
        self.setTextCursor(cursor)
        self.centerCursor()
        self.setFocus()

    def sizeHint(self):
        return QSize(600, 400)


class GOATAddMenu(QMenu):
    """Menu of the switches of an options file by sections and groups of
    the documentation. Emits ``insert(key, default value)``.
    """

    insert = Signal(str, str)

    def __init__(self, parent=None, switches=GOAT_SWITCHES):
        super(GOATAddMenu, self).__init__(parent)
        self.setTitle('Add')
        self.setToolTipsVisible(True)
        # Submenus are created and kept here, since the QMenu wrappers
        # returned by addMenu(title) may be deleted by PySide6
        self.menus = {}
        for key, (section, group, _type, _default, value, _description) \
                in switches.tooltips.items():
            menu = self.submenu(self, (section,), section)
            if group:
                menu = self.submenu(menu, (section, group), group)
            action = menu.addAction(key)
            action.setToolTip(tooltip_html(key, switches.tooltips))
            action.triggered.connect(
                lambda checked=False, k=key, v=value: self.insert.emit(k, v))

    def submenu(self, parent, path, title):
        """Returns the submenu of path, a section or (section, group),
        created in the parent menu if it does not exist yet.
        """
        if path not in self.menus:
            menu = QMenu(title, parent)
            menu.setToolTipsVisible(True)
            parent.addMenu(menu)
            note = goat_tooltips.group_notes.get(path)
            if note:
                menu.menuAction().setToolTip(note)
            self.menus[path] = menu
        return self.menus[path]


class GOATEdit(QWidget):
    """Editor of an options file with the tooltips of its switches and
    the API of B2Edit (setPlainText, toPlainText, document, ...).
    """

    def __init__(self, parent=None):
        super(GOATEdit, self).__init__(parent)
        self.path = ''  # Stencil to load with F2
        self.plainTextWidget = GOATPlainTextEdit(self)
        self.highlighter = self.plainTextWidget.highlighter
        layout = QVBoxLayout()
        layout.addWidget(self.plainTextWidget)
        layout.setContentsMargins(0, 0, 0, 0)
        self.setLayout(layout)
        self.setFocusProxy(self.plainTextWidget)

    def keyPressEvent(self, event):
        if event.key() == Qt.Key_F2:
            self.load_stencil()
        elif event.key() == Qt.Key_F5:
            self.highlighter.text = None
            self.highlighter.rehighlight()
        else:
            super(GOATEdit, self).keyPressEvent(event)

    def load_stencil(self):
        """Fills an empty editor with the stencil file self.path or with
        the defaults of all switches.
        """
        if self.plainTextWidget.toPlainText().strip():
            return
        text = defaults_text(self.highlighter.switches)
        if self.path and os.path.isfile(self.path):
            text, _encoding = read_text(self.path)
        self.plainTextWidget.setPlainText(text)
        self.plainTextWidget.document().setModified(True)

    def setPlainText(self, text):
        self.plainTextWidget.setPlainText(text)

    def toPlainText(self):
        return self.plainTextWidget.toPlainText()

    def setReadOnly(self, state):
        self.plainTextWidget.setReadOnly(state)

    def setPlaceholderText(self, text):
        self.plainTextWidget.setPlaceholderText(text)

    def document(self):
        return self.plainTextWidget.document()

    @Slot(str, str)
    def insert_option(self, key, value):
        self.plainTextWidget.insert_option(key, value)


class GOAToptions(QWidget):
    """GOAToptions(QWidget)

    Actor to edit GOAToptions.dat, the input file of GOAT, or
    SOoptions.dat of shapeopt in the run directory ``runDir`` or of the
    absolute ``fileName``. The toolbar has the Add menu of the switches of
    the file, open, reload, save and defaults. Unsaved changes are written
    by ``save_modified``, e.g. when the tab of the editor is left.
    """

    fileLoaded = Signal(str)
    fileSaved = Signal(str)

    def __init__(self, parent=None):
        super(GOAToptions, self).__init__(parent)
        self.setWindowTitle('GOAT options')
        self._runDir = ''
        self._fileName = GOAT_OPTIONS_FILE
        self.loaded_path = ''
        self.encoding = 'utf-8'  # of the loaded file, utf-8 for new files

        self.editor = GOATEdit(self)
        self.plainTextWidget = self.editor.plainTextWidget
        self.addMenu = GOATAddMenu(self)
        self.addMenu.insert.connect(self.editor.insert_option)

        self.toolbar = QToolBar(self)
        self.addButton = QToolButton(self.toolbar)
        self.addButton.setText('Add')
        self.addButton.setToolTip('Add a GOAT switch with its default value')
        self.addButton.setMenu(self.addMenu)
        self.addButton.setPopupMode(QToolButton.InstantPopup)
        self.toolbar.addWidget(self.addButton)
        self.openAction = self.action('Open…', self.open,
                                      'Open a GOAT options file',
                                      QKeySequence.Open)
        self.reloadAction = self.action('Reload', self.reload,
                                        'Read the file again and discard '
                                        'the changes')
        self.saveAction = self.action('Save', self.save,
                                      'Save the GOAT options file',
                                      QKeySequence.Save)
        self.defaultsAction = self.action(
            'Defaults', self.set_defaults,
            'Replace the text with the defaults of all switches')

        self.status = QLabel(self)
        self.status.setTextInteractionFlags(Qt.TextSelectableByMouse)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(2)
        layout.addWidget(self.toolbar)
        layout.addWidget(self.editor)
        layout.addWidget(self.status)
        self.setFocusProxy(self.editor)

        self.status_timer = QTimer(self)
        self.status_timer.setSingleShot(True)
        self.status_timer.setInterval(300)
        self.status_timer.timeout.connect(self.update_status)
        self.plainTextWidget.textChanged.connect(self.status_timer.start)
        self.plainTextWidget.modificationChanged.connect(
            self.update_status)
        self.update_status()

    def action(self, text, slot, tooltip, shortcut=None):
        action = QAction(text, self)
        action.setToolTip(tooltip)
        if shortcut is not None:
            action.setShortcut(shortcut)
            action.setShortcutContext(Qt.WidgetWithChildrenShortcut)
            self.addAction(action)
        action.triggered.connect(slot)
        self.toolbar.addAction(action)
        return action

    def path(self):
        """Path of the options file from runDir and fileName."""
        if self._runDir and not os.path.isabs(self._fileName):
            return os.path.join(self._runDir, self._fileName)
        return self._fileName

    def switches(self):
        """The switch set of the options file."""
        return self.editor.highlighter.switches

    def set_switches(self, switches):
        """Uses the switches of another options file for highlighting,
        tooltips, the Add menu and the defaults.
        """
        if switches is self.switches():
            return
        self.editor.highlighter.set_switches(switches)
        old_menu = self.addMenu
        self.addMenu = GOATAddMenu(self, switches)
        self.addMenu.insert.connect(self.editor.insert_option)
        self.addButton.setMenu(self.addMenu)
        self.addButton.setToolTip('Add a %s switch with its default value'
                                  % switches.program)
        old_menu.deleteLater()

    @Slot()
    def update_status(self):
        switches, unknown, repeated, ignored = \
            self.editor.highlighter.summary()
        path = self.loaded_path or self.path()
        program = self.switches().program
        text = os.path.basename(path) if path else 'GOAT options'
        if self.editor.document().isModified():
            text += ' *'
        text += ': %d %s switches' % (switches, program)
        tooltip = [path]
        if unknown:
            text += ', <font color=darkorange>%d not read by %s</font>' \
                % (len(unknown), program)
            tooltip.append('Not read by %s: ' % program + ', '.join(unknown))
        if ignored:
            text += ', <font color=red>%d repeated ignored</font>' % ignored
            tooltip.append('Repeated: ' + ', '.join(repeated))
        self.status.setText(text)
        self.status.setToolTip('\n'.join(tooltip))

    @Slot()
    def load(self):
        """Reads the options file of runDir and fileName. If it does not
        exist yet, F2 inserts the stencil or the defaults.
        """
        path = self.path()
        self.loaded_path = path
        self.set_switches(switches_for(path))
        self.encoding = 'utf-8'
        self.editor.path = ''
        self.editor.setPlainText('')
        self.editor.setReadOnly(False)
        if not path:
            return
        if os.path.isfile(path):
            try:
                text, self.encoding = read_text(path)
                self.editor.setPlainText(text)
                self.editor.setReadOnly(not os.access(path, os.W_OK))
                self.fileLoaded.emit(path)
            except OSError as error:
                self.editor.setPlaceholderText(str(error))
                self.editor.setReadOnly(True)
        else:
            directory = os.path.dirname(os.path.abspath(path))
            name = os.path.basename(path)
            stencils = [path + '.stencil',
                        os.path.join(directory, '..', 'baserun', name)]
            stencil = next((s for s in stencils if os.path.isfile(s)), '')
            self.editor.path = stencil
            if os.access(directory, os.W_OK):
                self.editor.setPlaceholderText(
                    name + ' does not exist yet. Press F2 to insert '
                    + ('the stencil ' + os.path.relpath(stencil, directory)
                       if stencil else 'the defaults of all %s switches'
                       % self.switches().program)
                    + ', use the Add menu or start typing here.')
            else:
                self.editor.setPlaceholderText(
                    name + ' cannot be saved in ' + directory)
                self.editor.setReadOnly(True)
        self.update_status()

    @Slot()
    def reload(self):
        if self.editor.document().isModified():
            answer = QMessageBox.question(
                self, 'Reload ' + os.path.basename(self.path()),
                'Discard the changes and read the file again?')
            if answer != QMessageBox.Yes:
                return
        self.load()

    @Slot()
    def open(self):
        self.save_modified()
        path, _filter = QFileDialog.getOpenFileName(
            self, 'Open GOAT options', os.path.dirname(self.path()) or '.',
            'GOAT options (GOAToptions*.dat SOoptions*.dat *.dat);;'
            'All files (*)')
        if path:
            self._fileName = path
            self.load()

    @Slot()
    def save(self):
        """Writes the options file in the encoding it was read with.
        Returns True if it is saved.
        """
        path = self.loaded_path or self.path()
        if not path:
            return False
        text = self.editor.toPlainText()
        try:
            text.encode(self.encoding)  # Check before truncating the file
            with open(path, 'w', encoding=self.encoding) as f:
                f.write(text)
        except (OSError, UnicodeEncodeError) as error:
            logging.error(error)
            QMessageBox.warning(self, 'Save GOAT options',
                                'Could not save %s:\n%s' % (path, error))
            return False
        self.editor.document().setModified(False)
        logging.info('Saved ' + path)
        self.fileSaved.emit(path)
        return True

    @Slot()
    def save_modified(self):
        """Saves the file if it has been modified. Returns False if it could
        not be saved.
        """
        if self.editor.document().isModified():
            return self.save()
        return True

    @Slot()
    def set_defaults(self):
        if self.editor.toPlainText().strip():
            answer = QMessageBox.question(
                self, 'GOAT defaults',
                'Replace the text with the defaults of all %s switches?'
                % self.switches().program)
            if answer != QMessageBox.Yes:
                return
        self.plainTextWidget.selectAll()
        self.plainTextWidget.insertPlainText(defaults_text(self.switches()))
        self.plainTextWidget.moveCursor(QTextCursor.Start)

    @Slot(str, str)
    def insert_option(self, key, value):
        self.editor.insert_option(key, value)

    def sizeHint(self):
        return QSize(600, 400)

    def getRundir(self):
        return self._runDir

    @Slot(str)
    def setRundir(self, directory):
        """
        Args:
             directory (str): Absolute path to the run directory with
             GOAToptions.dat. Unsaved changes of the previous file are saved.
        """
        if directory == self._runDir:
            return
        self.save_modified()
        self._runDir = directory
        self.load()

    runDir = Property(str, getRundir, setRundir,
                      doc='Absolute path to the run directory of GOAT')

    def getFileName(self):
        return self._fileName

    @Slot(str)
    def setFileName(self, name):
        if name == self._fileName:
            return
        self.save_modified()
        self._fileName = name
        if self._runDir or os.path.isabs(name):
            self.load()

    fileName = Property(str, getFileName, setFileName,
                        doc='Options file name in runDir or absolute path')


if __name__ == '__main__':
    import sys
    from PySide6.QtWidgets import QApplication, QMainWindow

    app = QApplication(sys.argv)

    class Standalone(QMainWindow):
        def __init__(self, path):
            super(Standalone, self).__init__()
            self.options = GOAToptions(self)
            self.setCentralWidget(self.options)
            self.options.fileName = os.path.abspath(path)
            self.setWindowTitle(os.path.basename(path))

        def closeEvent(self, event):
            if not self.options.save_modified():
                event.ignore()  # Keep the changes that could not be saved
                return
            super(Standalone, self).closeEvent(event)

    mainwindow = Standalone(sys.argv[1] if len(sys.argv) > 1
                            else GOAT_OPTIONS_FILE)
    mainwindow.resize(800, 700)
    mainwindow.show()
    sys.exit(app.exec())
