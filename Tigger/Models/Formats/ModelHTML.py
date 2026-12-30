# -*- coding: utf-8 -*-
#
# % $Id$
#
#
# Copyright (C) 2002-2011
# The MeqTree Foundation & 
# ASTRON (Netherlands Foundation for Research in Astronomy)
# P.O.Box 2, 7990 AA Dwingeloo, The Netherlands
#
# This program is free software; you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation; either version 2 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program; if not, see <http://www.gnu.org/licenses/>,
# or write to the Free Software Foundation, Inc., 
# 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
#
from __future__ import print_function, division, absolute_import
import ast
import math
import time
import traceback
from html.parser import HTMLParser

import Kittens.utils

_verbosity = Kittens.utils.verbosity(name="lsmhtml")
dprint = _verbosity.dprint
dprintf = _verbosity.dprintf

from Tigger.Models import ModelClasses

DefaultExtension = "lsm.html"

# NumPy scalar types whose repr() can appear in an inline value (NumPy 2 writes
# e.g. "np.float64(1.5)"), mapped to the builtin type they are read back as.
_NUMPY_SCALARS = dict(float64=float, float32=float, float16=float, longdouble=float,
                      int64=int, int32=int, int16=int, int8=int,
                      uint64=int, uint32=int, uint16=int, uint8=int,
                      complex128=complex, complex64=complex, bool_=bool, str_=str)
_NUMPY_CONSTANTS = dict(True_=True, False_=False, nan=math.nan, inf=math.inf)
_NAMES = dict(nan=math.nan, inf=math.inf)


def _literal(node):
    """Evaluates one node of a parsed inline value, accepting only literals."""
    if isinstance(node, ast.Constant):
        return node.value
    if isinstance(node, ast.Name) and node.id in _NAMES:
        return _NAMES[node.id]
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
        value = _literal(node.operand)
        if isinstance(value, (int, float, complex)) and not isinstance(value, bool):
            return +value if isinstance(node.op, ast.UAdd) else -value
    if isinstance(node, ast.BinOp) and isinstance(node.op, (ast.Add, ast.Sub)):
        # complex numbers as repr() writes them: (1+2j), (-0-1j)
        left, right = _literal(node.left), _literal(node.right)
        if (isinstance(left, (int, float)) and not isinstance(left, bool)
                and isinstance(right, complex)):
            return left + right if isinstance(node.op, ast.Add) else left - right
    if isinstance(node, ast.Tuple):
        return tuple(_literal(elt) for elt in node.elts)
    if isinstance(node, ast.List):
        return [_literal(elt) for elt in node.elts]
    if isinstance(node, ast.Set):
        return set(_literal(elt) for elt in node.elts)
    if isinstance(node, ast.Dict) and None not in node.keys:
        return {_literal(key): _literal(value) for key, value in zip(node.keys, node.values)}
    if (isinstance(node, ast.Attribute) and isinstance(node.value, ast.Name)
            and node.value.id in ("np", "numpy") and node.attr in _NUMPY_CONSTANTS):
        return _NUMPY_CONSTANTS[node.attr]
    if (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
            and isinstance(node.func.value, ast.Name) and node.func.value.id in ("np", "numpy")
            and node.func.attr in _NUMPY_SCALARS and len(node.args) == 1 and not node.keywords):
        return _NUMPY_SCALARS[node.func.attr](_literal(node.args[0]))
    raise ValueError("unsupported inline value: %s" % ast.dump(node))


def parse_value(text):
    """Parses an inline mdlval without executing it.

    Accepts the Python literals that renderAttrMarkup() writes with repr(), the
    names nan and inf, and NumPy scalar reprs such as np.float64(1.5). Anything
    else (other names, calls, attribute lookups, operators) raises ValueError.
    """
    return _literal(ast.parse(text.strip(), mode="eval").body)


def save(model, filename, sources=None, **kw):
    if sources is None:
        sources = model.sources
    fobj = open(filename, 'w')
    fobj.write("""<HTML><BODY mdltype=SkyModel>\n""")
    if model.name is not None:
        fobj.write(model.renderAttrMarkup('name', model.name, tags='TITLE', verbose="Sky model: "))
        fobj.write("\n")
    # write list of sources
    fobj.write("""<H1>Source list</H1>\n<TABLE BORDER=1 FRAME=box RULES=all CELLPADDING=5>\n""")
    for src in sources:
        fobj.write(src.renderMarkup(tags=["TR\n", "TD"]))
        fobj.write("\n")
    fobj.write("""</TABLE>\n""")
    # plot styles
    if model.plotstyles is not None:
        fobj.write("""<H1>Plot styles</H1>\n<TABLE BORDER=1 FRAME=box RULES=all CELLPADDING=5>\n""")
        fobj.write(model.renderAttrMarkup('plotstyles', model.plotstyles, tags=['A', 'TR\n', 'TD'], verbose=""))
        fobj.write("""</TABLE>\n""")
    # other attributes
    fobj.write("\n")
    fobj.write("""<H1>Other properties</H1>\n""")
    if model.pbexp is not None:
        fobj.write("<P>")
        fobj.write(model.renderAttrMarkup('pbexp', model.pbexp, tags='A', verbose="Primary beam expression: "))
        fobj.write("</P>\n")
    if model.freq0 is not None:
        fobj.write("<P>")
        fobj.write(model.renderAttrMarkup('freq0', model.freq0, tags='A', verbose="Reference frequency, Hz: "))
        fobj.write("</P>\n")
    if model.ra0 is not None or model.dec0 is not None:
        fobj.write("<P>")
        fobj.write(model.renderAttrMarkup('ra0', model.ra0, tags='A', verbose="Field centre ra: "))
        fobj.write(model.renderAttrMarkup('dec0', model.dec0, tags='A', verbose="dec: "))
        fobj.write("</P>\n")
    for attr, value in model.getExtraAttributes():
        if attr not in ("pbexp", "freq0", "ra0", "dec0"):
            fobj.write("<P>")
            fobj.write(model.renderAttrMarkup(attr, value, tags='A'))
            fobj.write("</P>\n")
    fobj.write("""</BODY></HTML>\n""")


def load(filename, **kw):
    parser = ModelIndexParser()
    parser.reset()
    for line in open(filename):
        parser.feed(line)
    parser.close()
    if not parser.toplevel_objects:
        raise RuntimeError("failed to load sky model from file %s" % filename)
    return parser.toplevel_objects[0]


class ModelIndexParser(HTMLParser):
    def reset(self):
        HTMLParser.reset(self)
        self.objstack = []
        self.tagstack = []
        self.toplevel_objects = []

    def end(self):
        dprintf(4, "end")

    def handle_starttag(self, tag, attrs):
        dprint(4, "start tag", tag, attrs)
        attrs = dict(attrs)
        # append tag to tag stack. Second element in tuple indicates whether
        # tag is associated with the start of an object definition
        self.tagstack.append([tag, None])
        # see if attributes describe an LSM object
        # 'type' is an object class
        mdltype = attrs.get('mdltype')
        if not mdltype:
            return
        # 'attr' is an attribute name. If this is set, then the object is an attribute
        # of the parent-level class
        mdlattr = attrs.get('mdlattr')
        # 'value' is a value. If this is set, then the object can be created from a string
        mdlval = attrs.get('mdlval')
        dprintf(3, "model item type %s, attribute %s, inline value %s\n", mdltype, mdlattr, mdlval)
        if mdlattr and not self.objstack:
            dprintf(3, "WARNING: attribute %s at top level, ignoring\n", mdlattr)
            return
        # Now look up the class in our globals, or in ModelClasses
        typeobj = ModelClasses.AtomicTypes.get(mdltype) or ModelClasses.__dict__.get(mdltype)
        if not callable(typeobj):
            dprintf(3, "WARNING: unknown object type %s, ignoring\n", mdltype)
            return
        # see if object value is inlined
        if mdlval is not None:
            try:
                obj = typeobj(parse_value(mdlval))
            except:
                traceback.print_exc()
                dprintf(3, "WARNING: failed to create object of type %s from string value '%s', ignoring\n", mdltype,
                        mdlval)
                return
            self.add_object(mdlattr, obj)
        # else add object to stack and start accumulating attributes
        else:
            # change entry on tagstack to indicate that this tag started an object
            self.tagstack[-1][1] = len(self.objstack)
            # append object entry to stack -- we'll create the object when a corresponding end-tag
            # is encountered.
            self.objstack.append([mdlattr, typeobj, [], {}])

    def handle_endtag(self, endtag):
        dprint(4, "end tag", endtag)
        # close all tags from top of stack, until we hit this one's start tag
        while self.tagstack:
            tag, nobj = self.tagstack.pop(-1)
            dprint(4, "closing tag", tag)
            # if tag corresponds to an object, create object
            if nobj is not None:
                self.close_stack_object()
            if tag == endtag:
                break

    def add_object(self, attr, obj):
        """Adds object to model."""
        # if no object stack, then object is a top-level container
        if not self.objstack:
            if attr:
                dprintf(0, "WARNING: attribute %s at top level, ignoring\n", attr)
                return
            self.toplevel_objects.append(obj)
        # else  add object as attribute or argument of top container in the stack
        else:
            if attr:
                self.objstack[-1][3][attr] = obj
            else:
                self.objstack[-1][2].append(obj)

    def close_stack_object(self):
        """This function is called when an object from the top of the stack needs to be created.
        Stops accumulating attributes and calls the object constructor."""
        mdlattr, typeobj, args, kws = self.objstack.pop(-1)
        # create object
        try:
            if typeobj in (list, tuple):
                obj = typeobj(args)
            else:
                obj = typeobj(*args, **kws)
        except:
            traceback.print_exc()
            dprintf(0, "WARNING: failed to create object of type %s for attribute %s, ignoring\n", typeobj, mdlattr)
            return
        # add the object to model
        self.add_object(mdlattr, obj)


import Tigger.Models.Formats

Tigger.Models.Formats.registerFormat("Tigger", load, "Tigger sky model", (".lsm.html",), export_func=save)
