r"""
Homotopy test on maps

This module introduced two classes: :class:`QuadSystem` and :class:`Geodesic`.
"""
# ****************************************************************************
#  This file is part of combisurf
#
#       Copyright (C) 2026 Oscar Fontaine
#
#  This program is free software; you can redistribute it and/or
#  modify it under the terms of the GNU General Public License
#  as published by the Free Software Foundation; either version 2
#  of the License, or (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License for more details.
#
#  You should have received a copy of the GNU General Public License
#  along with this program; if not, write to the Free Software
#  Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.
# ****************************************************************************


from combisurf import OrientedMap
from collections import deque
from combisurf.permutation import perm_cycles_to_string, perm_cycles
from combisurf.word import word_init, word_min_lex_rotation_index
from array import array


def turn_remove_at_end(s):
    r"""
    Remove a turn at the end of s if there is one.
    """
    if s:
        (t, num) = s.pop()
        if num > 1:
            s.append((t, num-1))

def turn_remove_at_start(s):
    r"""
    Remove a turn at the beginning of s if there is one.
    """
    if s:
        (t, num) = s.popleft()
        if num > 1:
            s.appendleft((t, num-1))

def turn_add_at_end(s, turn, num):
    r"""
    Add num turns at the end of s.
    """
    if num<=0:
        return
    if len(s) == 0:
        s.append((turn,num))
    else:
        if s[-1][0] == turn:
            (a,b) = s.pop()
            s.append((a, b + num))
        else:
            s.append((turn, num))

def turn_add_at_start(s, turn, num):
    r"""
    Add num turns at the beginning of s.
    """
    if num<=0:
        return
    if len(s) == 0:
        s.append((turn,num))
    else:
        if s[0][0] == turn:
            (a,b) = s.popleft()
            s.appendleft((a, b + num))
        else:
            s.appendleft((turn, num))
    

def turn_modif_at_end(s, mod, d):
    r"""
    Modify the last turn of s by mod.
    """
    if len(s) == 0:
        return
    (t, n) = s.pop()
    r = (t + mod) % d
    if n > 1:
        s.append((t, n-1))
        s.append((r, 1))
    else:
        turn_add_at_end(s, r, 1)

def turn_modif_at_start(s, mod, d):
    r"""
    Modify the first turn of s by mod.
    """
    if len(s) == 0:
        return
    (t, n) = s.popleft()
    r = (t + mod) % d
    if n > 1:
        s.appendleft((t, n-1))
        s.appendleft((r, 1))
    else:
        turn_add_at_start(s, r, 1)


def bracket_removal_at_end(Q, geo, s, positive, length, d):
    r"""
    Remove a bracket of length ``length`` at the end of geo with turn sequence s.
    """
    fp=Q.face_permutation(copy=False)
    if positive:
        l = deque([])
        for i in range(length + 1, 0, -1):
            edge = geo[-i]
            edge1 = Q._ep(edge)
            l.append(fp[fp[edge1]])
        for i in range(length + 2):
            geo.pop()
        geo = geo.extend(l)
        s.pop()
        if length != 0:
            s.pop()
        turn_modif_at_end(s, -1, d)
        turn_add_at_end(s, d - 2, length)
    else:
        l=deque([])
        for i in range(length + 1, 0, -1):
            edge = fp[fp[geo[-i]]]
            edge1 = Q._ep(edge)
            l.append(edge1)
        for _ in range(length + 2):
            geo.pop()
        geo = geo.extend(l)
        s.pop()
        if length != 0:
            s.pop()
        turn_modif_at_end(s, 1, d)
        turn_add_at_end(s, 2, length)


def bracket_removal_at_start(Q, geo, s, positive, length, d):
    r"""
    Remove a bracket of length ``length`` at the beginning of geo with turn sequence s.
    """
    fp=Q.face_permutation(copy=False)
    if positive:
        l = deque([])
        for i in range(length + 1):
            edge = geo[i]
            edge1 = Q._ep(edge)
            l.appendleft(fp[fp[edge1]])
        for i in range(length + 2):
            geo.popleft()
        geo = geo.extendleft(l)
        s.popleft()
        if length != 0:
            s.popleft()
        turn_modif_at_start(s, -1, d)
        turn_add_at_start(s, d - 2, length)
    else:
        l=deque([])
        for i in range(length + 1):
            edge = fp[fp[geo[i]]]
            edge1 = Q._ep(edge)
            l.appendleft(edge1)
        for _ in range(length + 2):
            geo.popleft()
        geo = geo.extendleft(l)
        s.popleft()
        if length != 0:
            s.popleft()
        turn_modif_at_start(s, 1, d)
        turn_add_at_start(s, 2, length)


def has_bracket_at_end(s, turn, d):
    r"""
    Return the bracket that the turn ``turn`` closes at the end of the turn sequence ``s``, or ``None``.

    The bracket is returned as the pair ``(positive, length)`` of arguments
    of :func:`bracket_removal_at_end`: whether it is `1 2^k 1` or `-1 -2^k -1`, and
    its number `k` of turns `\pm 2`.

    EXAMPLES::

        sage: from collections import deque
        sage: from combisurf.quad_system import has_bracket_at_end
        sage: has_bracket_at_end(deque([(3, 1), (1, 1)]), 1, 8)
        (True, 0)
        sage: has_bracket_at_end(deque([(1, 1), (2, 3)]), 1, 8)
        (True, 3)
        sage: has_bracket_at_end(deque([(7, 1), (6, 2)]), 7, 8)
        (False, 2)
        sage: has_bracket_at_end(deque([(7, 1), (6, 2)]), 1, 8) is None
        True
    """
    if turn == 1:
        one, two, positive = 1, 2, True
    elif turn == d - 1:
        one, two, positive = d - 1, d - 2, False
    else:
        return None
    if s and s[-1][0] == one:
        return positive, 0
    if len(s) >= 2 and s[-1][0] == two and s[-2][0] == one:
        return positive, s[-1][1]
    return None


def has_bracket_at_start(s, turn, d):
    r"""
    Return the bracket that the turn ``turn`` opens at the beginning of the turn sequence ``s``, or ``None``.

    This is :func:`has_bracket_at_end` at the other end, see
    :func:`bracket_removal_at_start`.

    EXAMPLES::

        sage: from collections import deque
        sage: from combisurf.quad_system import has_bracket_at_start
        sage: has_bracket_at_start(deque([(2, 3), (1, 1)]), 1, 8)
        (True, 3)
        sage: has_bracket_at_start(deque([(7, 1), (3, 1)]), 7, 8)
        (False, 0)
    """
    if turn == 1:
        one, two, positive = 1, 2, True
    elif turn == d - 1:
        one, two, positive = d - 1, d - 2, False
    else:
        return None
    if s and s[0][0] == one:
        return positive, 0
    if len(s) >= 2 and s[0][0] == two and s[1][0] == one:
        return positive, s[0][1]
    return None


class QuadSystem(OrientedMap):
    r"""
        A quad system is a map with two vertices of degree 4*g and where every face has degree 4.
    """

    def __init__(self, vp=None, fp=None, check=True):
        # We should have a way to define a QuadSystem directly from an OrientedMap 
        super().__init__(vp=vp, fp=fp, mutable=False, check=False) # cannot maintain mutable QuadSystem
        self._rotate_list = [] # work only if the OrientedMap is relabelled. Should rise an Exception for that.
        for h in self.half_edges():
            self._rotate_list.append([h])
            current = self._vp[h]
            while current != h:
                self._rotate_list[h].append(current)
                current = self._vp[current]
        self._turn = list(self.half_edges())
        label = 0
        for v in self.vertices(): # we label each edge with a integer such that the difference between label[e] and label[e'] is the number of turns between e and e'.
            for e in v:
                self._turn[e] = label
                label += 1
        self._genus = 1 - self.euler_characteristic()//2
        if check:
            self._check()    
    
    def _check(self, error=RuntimeError):
        super()._check(error)
        if self.euler_characteristic() != 2 - 2*self._genus:
            raise ValueError("the genus is not related to the Euler characteristic")
        for face in self.faces():
            if len(face) != 4:
                raise ValueError(f"face {face} has degree {len(face)} but should have degree 4")
        for vertex in self.vertices():
            if len(vertex) != 4 * self.genus():
                raise ValueError(f"vertex {vertex} has degree {len(face)} but should have degree {4 * self.genus()}")

    def __str__(self):
        vp_cycles = perm_cycles(self._vp)
        vertices = perm_cycles_to_string(vp_cycles, edge_like=True)
        fp_cycles = perm_cycles(self._fp)
        faces = perm_cycles_to_string(fp_cycles, edge_like=True)
        return f"QuadSystem(\"{vertices}\", \"{faces}\")"

    __repr__ = __str__
        
    def genus(self):
        return self._genus

    def turn_around_vertex(self, h0, h1):
        r"""
        Compute the number of turn from dart h0 to dart h1 around a vertex.
        """
        l0 = self._turn[h0]
        l1 = self._turn[h1]
        if l0 // (4 * self.genus()) != l1 // (4 * self.genus()):
            raise ValueError(f"the two half_edges {h0} and {h1} do not belong to the same vertex")
        nl0 = l0 % (4 * self._genus)
        nl1 = l1 % (4 * self._genus)
        if nl0 <= nl1:
            return nl1 - nl0
        else:
            return 4 * self._genus + nl1 - nl0


class QuadSystemReduction:

    r"""
    The projection from an OrientedMap to a QuadSystem.

    If only m is provided, it will give compute a QuadSystem with two vertices.
    """

    def __init__(self, m, quad_system=None, proj=None, check=True):
        r"""
        INPUT:

        - ``m`` -- the original oriented map

        - ``quad_system`` -- ``None`` or the quad_system at the end of the projection

        - proj -- ``None`` or the projection from ``m`` to ``quad_system``

        - ``check`` (boolean, default ``True``) -- whether to perform consistency checks of
          the data
        """
        
        if check:
            m._check()
            m._assert_connected()
            if m.has_folded_edge():
                raise NotImplementedError
            if m.genus() == 0:
                raise ValueError("cannot look for homotopy in genus 0")
            elif m.genus() == 1:
                raise ValueError("quad systems are not effective in genus 1")

        self._origin_map = m.copy(mutable=False)
        
        if quad_system is None or proj is None:
            qredprov = m.quad_system(relabel=True, mapping=True, mutable=False, check=check)
            self._quad_system = qredprov._quad_system
            self._proj = qredprov._proj
        else:
            if check:
                if not isinstance(quad_system, QuadSystem):
                    raise ValueError(f"the quad_system {quad_system} must be a quad_system")
                quad_system._check()

        self._quad_system = quad_system
        self._proj = proj

    def _check(self):
        self._origin_map._check()
        if self._genus < 2:
            raise ValueError(f"quad system {self} has genus {self._genus} but it should be at least 2")
        self._quad_system._check()

    def __eq__(self, other):
        return (self._origin_map == other._origin_map) and (self._quad_system == other._quad_system) and (self._proj == other._proj)

    def __repr__(self, *args, **kwds):
        return f"QuadSystemReduction({self._origin_map.__repr__(*args, **kwds)}, {self._quad_system.__repr__(*args, **kwds)}, {self._proj})"

    
    def apply(self, data):
        r"""
        Apply the QuadSystemReduction to the element of data and return them as an array.
        """
        res = array('i')
        for elt in data:
            for edge in self._proj[elt]:
                res.append(edge)
        return res


class Geodesic:
    r"""
    A geodesic in a quadsystem

    A geodesic is a shortest walk in its free homotopy class. A geodesic is seen as a walk encoded by a deque with a given turn sequence.
    """

    def __init__(self, Q, geo=None, turn=None, check=False):
        r"""
        INPUT:
            
            - ``Q`` -- the underlying quadsystem
            - ``geo`` -- ``None`` or the walk corresponding to the geodesic
            - ``turn`` -- ``None`` or the turn sequence corresponding to ``geo``
            - ``check`` (boolean, default ``False``) -- whether to perform consistency checks of
          the data

        EXAMPLES::

            sage: from combisurf import OrientedMap, QuadSystem, Geodesic
            sage: from array import array
            sage: m = OrientedMap(vp=[[0, 2, 4, 6], [5, 8, 10, 12], [3, 11, 13, 7, 1, 9]])
            sage: Q = m.quad_system(array('i', [-1, 1, 5]), array('i', [-1, 9]), relabel=True)
            sage: Q
            QuadSystem("(0,4,5,3,1,2,6,7)(~0,~3,~6,~4,~1,~7,~5,~2)", "(0,~2,1,~4)(~0,7,~1,3)(2,~5,4,~6)(~3,5,~7,6)")
            sage: p = Geodesic(Q)
            sage: TestSuite(p).run()
        """
        self._quad_system = Q.copy(mutable=False)
        if geo == None or not geo:
            self._geodesic = deque([])
            self._turn_sequence = deque([])
        elif turn == None:
            if check:
                raise NotImplementedError
            self._geodesic = deque(geo)
            self._turn_sequence = deque([])
            h0 = geo[0]
            for index in range(1, len(geo)):
                h1 = geo[index]
                turn_add_at_end(self._turn_sequence, Q.turn_around_vertex(Q._ep(h0), h1), 1)
                h0 = h1
        else:
            if check:
                raise NotImplementedError
            self._geodesic = deque(geo)
            self._turn_sequence = deque(turn)
                
    def _check(self):
        r"""
        Check if the turn sequence corresponds to the geodesic.
        
        :TODO: check the existence of brackets
        """

        if len(self._geodesic) == 0 and len(self._turn_sequence) != 0:
            raise ValueError(f"geodesic {self} is empty but has a non empty turn sequence")
        elif len(self._geodesic) == 0 and len(self._turn_sequence) == 0:
            return
        else:
            length = 1
            for elt in self._turn_sequence:
                length += elt[1]
            if length != len(self._geodesic):
                raise ValueError("the length of the turn sequence does not correspond to the length of the geodesic")

            cur_turn = 0
            cur_in_turn = 0
            for i in range(len(self._geodesic)-1):
                real_turn = self._quad_system.turn_around_vertex(self._quad_system._ep(self._geodesic[i]), self._geodesic[i+1])
                if real_turn == 0:
                    raise ValueError(f"geodesic {self} has a spur after {self._geodesic[i]}")
                if real_turn != self._turn_sequence[cur_turn][0]:
                    raise ValueError(f"the turn between {self._geodesic[i]} and {self._geodesic[i+1]} does not match the turn in the turn sequence")
                else:
                    cur_in_turn += 1
                    if cur_in_turn == self._turn_sequence[cur_turn][1]:
                        cur_turn += 1
                        cur_in_turn = 0

            
    def __eq__(self, other):
        return (self._quad_system == other._quad_system) and (self._geodesic == other._geodesic)

    def __repr__(self, *args, **kwds):
        return f"Geodesic \"{self._geodesic}\" with turns \"{self._turn_sequence}\""

    def __len__(self):
        r"""
        Return the length of the geodesic.
        
        EXAMPLES::

            sage: from combisurf import OrientedMap, QuadSystem, Geodesic
            sage: from array import array
            sage: m = OrientedMap(vp=[[0, 2, 4, 6], [5, 8, 10, 12], [3, 11, 13, 7, 1, 9]])
            sage: Q = m.quad_system(array('i', [-1, 1, 5]), array('i', [-1, 9]), relabel=True)
            sage: Q
            QuadSystem("(0,4,5,3,1,2,6,7)(~0,~3,~6,~4,~1,~7,~5,~2)", "(0,~2,1,~4)(~0,7,~1,3)(2,~5,4,~6)(~3,5,~7,6)")
            sage: p = Geodesic(Q)
            sage: len(p)
            0
            sage: q = Geodesic(Q, [2, 5, 8, 1])
            sage: len(q)
            4
        """
        return len(self._geodesic)
    
    def __iter__(self):
        r"""
        EXAMPLES::

            sage: from combisurf import OrientedMap, QuadSystem, Geodesic
            sage: from array import array
            sage: m = OrientedMap(vp=[[0, 2, 4, 6], [5, 8, 10, 12], [3, 11, 13, 7, 1, 9]])
            sage: Q = m.quad_system(array('i', [-1, 1, 5]), array('i', [-1, 9]), relabel=True)
            sage: Q
            QuadSystem("(0,4,5,3,1,2,6,7)(~0,~3,~6,~4,~1,~7,~5,~2)", "(0,~2,1,~4)(~0,7,~1,3)(2,~5,4,~6)(~3,5,~7,6)")
            sage: p = Geodesic(Q)
            sage: list(iter(p))
            []
            sage: q = Geodesic(Q, [2, 5, 8, 1])
            sage: list(iter(q))
            [2, 5, 8, 1]
        """
        yield from self._geodesic

    def add_edge(self, e):
        r"""
        Add an edge at the end of self and perform simplification to maintain it geodesical.

        EXAMPLES::

            sage: from combisurf import OrientedMap, QuadSystem, Geodesic
            sage: from array import array
            sage: m = OrientedMap(vp=[[0, 2, 4, 6], [5, 8, 10, 12], [3, 11, 13, 7, 1, 9]])
            sage: Q = m.quad_system(array('i', [-1, 1, 5]), array('i', [-1, 9]), relabel=True)
            sage: Q
            QuadSystem("(0,4,5,3,1,2,6,7)(~0,~3,~6,~4,~1,~7,~5,~2)", "(0,~2,1,~4)(~0,7,~1,3)(2,~5,4,~6)(~3,5,~7,6)")
            sage: p = Geodesic(Q)
            sage: p.add_edge(12)
            sage: p.add_edge(9)
            sage: p.add_edge(6)
            sage: p.add_edge(9)
            sage: p
            Geodesic "deque([12, 9, 6, 9])" with turns "deque([(1, 1), (2, 2)])"
            sage: p.add_edge(10)
            sage: p
            Geodesic "deque([4, 15, 4])" with turns "deque([(6, 2)])"
            sage: p.add_edge(5)
            sage: p
            Geodesic "deque([4, 15])" with turns "deque([(6, 1)])"
            sage: p.add_edge(0)
            sage: p.add_edge(7)
            sage: p
            Geodesic "deque([4, 3])" with turns "deque([(5, 1)])"
            sage: p.add_edge(6)
            sage: p.add_edge(1)
            sage: p
            Geodesic "deque([4, 15])" with turns "deque([(6, 1)])"
            sage: p.add_edge(12)
            sage: p.add_edge(1)
            sage: p.add_edge(14)
            sage: p
            Geodesic "deque([4, 11, 2])" with turns "deque([(7, 1), (2, 1)])"
        """

        Q = self._quad_system
        fp = Q.face_permutation(copy=False)
        d = 4 * self._quad_system.genus()
        if len(self._geodesic) == 0:
            self._geodesic.append(e)
        else:
            pre = self._geodesic[-1]
            newturn = Q.turn_around_vertex(Q._ep(pre), e)
            bracket = has_bracket_at_end(self._turn_sequence, newturn, d)
            
            if newturn == 0: #spur
                self._geodesic.pop()
                turn_remove_at_end(self._turn_sequence)
            elif not bracket is None:
                positive, length = bracket
                bracket_removal_at_end(Q, self._geodesic, self._turn_sequence, positive, length, d)
            else:
                self._geodesic.append(e)
                turn_add_at_end(self._turn_sequence, newturn, 1)


    def add_edge_left(self, e):
        r"""
        Add an edge at the beginning of self and perform simplification to maintain it geodesical.

        EXAMPLES::

            sage: from combisurf import OrientedMap, QuadSystem, Geodesic
            sage: from array import array
            sage: m = OrientedMap(vp=[[0, 2, 4, 6], [5, 8, 10, 12], [3, 11, 13, 7, 1, 9]])
            sage: Q = m.quad_system(array('i', [-1, 1, 5]), array('i', [-1, 9]), relabel=True)
            sage: Q
            QuadSystem("(0,4,5,3,1,2,6,7)(~0,~3,~6,~4,~1,~7,~5,~2)", "(0,~2,1,~4)(~0,7,~1,3)(2,~5,4,~6)(~3,5,~7,6)")
            sage: p = Geodesic(Q)
            sage: p.add_edge_left(10)
            sage: p.add_edge_left(9)
            sage: p.add_edge_left(6)
            sage: p.add_edge_left(9)
            sage: p
            Geodesic "deque([9, 6, 9, 10])" with turns "deque([(2, 2), (1, 1)])"
            sage: p.add_edge_left(12)
            sage: p
            Geodesic "deque([4, 15, 4])" with turns "deque([(6, 2)])"
            sage: p.add_edge_left(5)
            sage: p
            Geodesic "deque([15, 4])" with turns "deque([(6, 1)])"
            sage: p.add_edge_left(2)
            sage: p.add_edge_left(7)
            sage: p
            Geodesic "deque([1, 4])" with turns "deque([(5, 1)])"
            sage: p.add_edge_left(6)
            sage: p.add_edge_left(3)
            sage: p
            Geodesic "deque([15, 4])" with turns "deque([(6, 1)])"
            sage: p.add_edge_left(10)
            sage: p.add_edge_left(3)
            sage: p.add_edge_left(14)
            sage: p
            Geodesic "deque([0, 13, 4])" with turns "deque([(2, 1), (7, 1)])"
        """
        
        Q = self._quad_system
        fp = Q.face_permutation(copy=False)
        d = 4 * self._quad_system.genus()
        if len(self._geodesic) == 0:
            self._geodesic.appendleft(e)
        else:
            pre = self._geodesic[0]
            newturn = Q.turn_around_vertex(Q._ep(e), pre)
            bracket = has_bracket_at_start(self._turn_sequence, newturn, d)
            
            if newturn == 0: #spur
                self._geodesic.popleft()
                turn_remove_at_start(self._turn_sequence)
            elif not bracket is None:
                positive, length = bracket
                bracket_removal_at_start(Q, self._geodesic, self._turn_sequence, positive, length, d)
            else:
                self._geodesic.appendleft(e)
                turn_add_at_start(self._turn_sequence, newturn, 1)


    def origin_simplification(self):
        r"""
        Perform the geodesic simplification at the based point

        EXAMPLES::

            sage: from combisurf import OrientedMap, QuadSystem, Geodesic
            sage: from array import array
            sage: m = OrientedMap(vp=[[0, 2, 4, 6], [5, 8, 10, 12], [3, 11, 13, 7, 1, 9]])
            sage: Q = m.quad_system(array('i', [-1, 1, 5]), array('i', [-1, 9]), relabel=True)
            sage: Q
            QuadSystem("(0,4,5,3,1,2,6,7)(~0,~3,~6,~4,~1,~7,~5,~2)", "(0,~2,1,~4)(~0,7,~1,3)(2,~5,4,~6)(~3,5,~7,6)")
            sage: p = Geodesic(Q, [5, 12, 1, 4])
            sage: p.origin_simplification()
            sage: p
            Geodesic "deque([12, 1])" with turns "deque([(6, 1)])"
        """

        Q = self._quad_system
        fp = Q.face_permutation(copy=False)
        d = 4 * self._quad_system.genus()
        geo = self._geodesic
        s = self._turn_sequence
        if len(geo) == 0 or len(geo) % 2 == 1:
            return
        first_turn = Q.turn_around_vertex(Q._ep(geo[-1]), geo[0])
        
        while first_turn == 0 and geo: #spur
            geo.pop()
            geo.popleft()
            turn_remove_at_end(s)
            turn_remove_at_start(s)
            if geo:
                first_turn = Q.turn_around_vertex(Q._ep(geo[-1]), geo[0])

        bracket_at_end = has_bracket_at_end(s, first_turn, d)
        bracket_at_start = has_bracket_at_start(s, first_turn, d)

        if first_turn == 1 and len(s) == 1 and s[0][0] == 2: # whole geodesic bracket
            geo.pop()
            geo.popleft()
            l = deque([])
            for e in geo:
                e1 = Q._ep(e)
                l.append(fp[fp[e1]])
            geo.clear()
            geo.extend(l)
            s.append((d - 2, s[0][1] - 2))
            s.popleft()
            
        elif first_turn == d - 1 and len(s) == 1 and s[0][0] == d - 2: # whole geodesic bracket
            geo.pop()
            geo.popleft()
            l = deque([])
            for e in geo:
                e1 = fp[fp[e]]
                l.append(Q._ep(e1))
            geo.clear()
            geo.extend(l)
            s.append((2, s[0][1] - 2))
            s.popleft()

        elif not bracket_at_end is None: # bracket ending at the origin
            positive, length = bracket_at_end
            geo.popleft()
            turn_remove_at_start(s)
            bracket_removal_at_end(Q, geo, s, positive, length, d)
            self.origin_simplification() # there may now be a bracket starting at the origin

        elif not bracket_at_start is None: # bracket ending at the origin
            positive, length = bracket_at_start
            geo.pop()
            turn_remove_at_end(s)
            bracket_removal_at_start(Q, geo, s, positive, length, d)
            self.origin_simplification() # there may now be a bracket starting at the origin

        elif first_turn == 2 and (len(s) >= 2 or (len(s) == 1 and s[0][0] != 2)): # bracket containing the origin
            while first_turn == 2:
                geo.append(geo.popleft())
                (t, n) = s.popleft()
                if n != 1:
                    s.appendleft((t, n - 1))
                turn_add_at_end(s, 2, 1)
                first_turn = t
            if first_turn == 1:
                self.origin_simplification() # the bracket now starts at the origin so we can recursively call origin_simplification

        elif first_turn == d - 2 and (len(s) >= 2 or (len(s) == 1 and s[0][0] != d - 2)): # bracket containing the origin
            while first_turn == d - 2:
                geo.append(geo.popleft())
                (t, n) = s.popleft()
                if n != 1:
                    s.appendleft((t, n - 1))
                turn_add_at_end(s, d-2, 1)
                first_turn = t
            if first_turn == d - 1:
                self.origin_simplification() # the bracket now starts at the origin so we can recursively call origin_simplification

    def canonical(self):
        r"""
        Perform the right push to the cyclic geodesic path to make it canonical.

        EXAMPLES::

            sage: from combisurf import OrientedMap, QuadSystem, Geodesic
            sage: from array import array
            sage: m = OrientedMap(vp=[[0, 2, 4, 6], [5, 8, 10, 12], [3, 11, 13, 7, 1, 9]])
            sage: Q = m.quad_system(array('i', [-1, 1, 5]), array('i', [-1, 9]), relabel=True)
            sage: Q
            QuadSystem("(0,4,5,3,1,2,6,7)(~0,~3,~6,~4,~1,~7,~5,~2)", "(0,~2,1,~4)(~0,7,~1,3)(2,~5,4,~6)(~3,5,~7,6)")
            sage: p = Geodesic(Q, [7, 4])
            sage: p.canonical()
            sage: p
            Geodesic "deque([9, 14])" with turns "deque([(6, 1)])"
        """

        Q = self._quad_system
        fp = Q.face_permutation(copy=False)
        vp = Q.vertex_permutation(copy=False)
        d = 4 * self._quad_system.genus()
        geo = self._geodesic
        s = self._turn_sequence
        
        if len(geo) % 2 == 1:
            raise ValueError("This is not a cyclic geodesic path")
        elif len(geo) == 0:
            return
            
        first_turn = Q.turn_around_vertex(Q._ep(geo[-1]), geo[0])
        
        if first_turn == 2 and len(s) == 1 and s[0][0] == 2: # whole geodesic of turn 2
            l = deque([])
            for e in geo:
                e1 = Q._ep(e)
                l.append(fp[fp[e1]])
            geo.clear()
            geo.extend(l)
            m = s[0][1]
            s.clear()
            s.append((d - 2, m))
            
        else:
            for _ in range(len(geo)):
                if first_turn == 1: # left L
                    if len(s) == 0:
                        n1 = 0
                        n2 = 0
                    elif len(s) == 1 and s[0][0] == 2:
                        (t1, n1) = s.pop()
                        n2 = 0
                    elif s[0][0] == 2 and s[-1][0] == 2:
                        (t1, n1) = s.pop()
                        (t2, n2) = s.popleft()
                    elif s[0][0] == 2:
                        n1 = 0
                        (t2, n2) = s.popleft()
                    elif s[-1][0] == 2:
                        n2 = 0
                        (t1, n1) = s.pop()
                    else:
                        n1 = 0
                        n2 = 0
                        
                    if n1 != 0 and n2 != 0:
                        first_turn = d - 3
                    elif n1 != 0 or n2 != 0:
                        first_turn = d - 2
                    else:
                        first_turn = d - 1
                        
                    if len(s) == 0: # whole path bracket. Should have been cleared at origin_simplification
                        raise ValueError("the path was not geodesic")
                    elif len(s) == 1 and s[0][1] == 1: # whole geodesic is a L
                        (t3, n3) = s.pop()
                        if t3 == 3:
                            first_turn = d - 3
                            turn_add_at_end(s, d - 2, n2)
                            turn_add_at_end(s, d - 1, 1)
                            turn_add_at_end(s, d - 2, n1)
                            l = deque([])
                            e = geo[0]
                            e1 = Q._ep(e)
                            for j in range(n2):
                                e = geo[1 + j]
                                e1 = Q._ep(e)
                                l.append(fp[fp[e1]])
                            x = fp[vp[e1]]
                            l.append(x)
                            l.append(fp[x])
                            for j in range(n1 + 1, 1, -1):
                                e = geo[-j]
                                e1 = Q._ep(e)
                                l.append(fp[fp[e1]])
                            geo.clear()
                            geo.extend(l)
                        else:
                            turn_add_at_end(s, d - 2, n2 - 1)
                            if n2 != 0:
                                turn_add_at_end(s, d - 1, 1)
                            turn_add_at_end(s, t3 - 2, 1)
                            if n1 != 0:
                                turn_add_at_end(s, d - 1, 1)
                            turn_add_at_end(s, d - 2, n1 - 1)
                            l = deque([])
                            e = geo[0]
                            e1 = Q._ep(e)
                            for j in range(n2):
                                e = geo[1 + j]
                                e1 = Q._ep(e)
                                l.append(fp[fp[e1]])
                            x = vp[e1]
                            l.append(Q._ep(x))
                            y = geo[n2 + 1]
                            l.append(Q.previous_at_vertex(y))
                            for j in range(n1 + 1, 1, -1):
                                e = geo[-j]
                                e1 = Q._ep(e)
                                l.append(fp[fp[e1]])
                            geo.clear()
                            geo.extend(l)
                            
                    else: # general L
                        turn_modif_at_end(s, -1, d)
                        if n1 != 0:
                            turn_add_at_end(s, d - 1, 1)
                            turn_add_at_end(s, d - 2, n1 - 1)
                        turn_modif_at_start(s, -1, d)
                        if n2 != 0:
                            turn_add_at_start(s, d - 1, 1)
                            turn_add_at_start(s, d - 2, n2 - 1)
                        l = deque()
                        e = geo.popleft()
                        e1 = Q._ep(e)
                        for _ in range(n2):
                            e = geo.popleft()
                            e1 = Q._ep(e)
                            l.appendleft(fp[fp[e1]])
                        geo.appendleft(Q.previous_in_face(e1))
                        geo.extendleft(l)
                        l = deque()
                        e = geo.pop()
                        e1 = Q._ep(e)
                        for _ in range(n1):
                            e = geo.pop()
                            e1 = Q._ep(e)
                            l.appendleft(fp[fp[e1]])
                        l.appendleft(fp[e1])
                        geo.extend(l)
                geo.rotate()
                turn_add_at_start(s, first_turn, 1)
                (t1, n1) = s.pop()
                first_turn = t1
                if n1 != 1:
                    s.append((t1, n1 - 1))

        #put the geodesic in minimal lexicographic order
        word = word_init(list(geo))
        min_index = word_min_lex_rotation_index(word)
        for i in range(min_index):
            edge = geo.popleft()
            turn = Q.turn_around_vertex(Q._ep(geo[-1]), edge)
            geo.append(edge)
            turn_remove_at_start(s)
            turn_add_at_end(s, turn, 1)



class LazyGeodesic:
    r"""
    A geodesic in a quadsystem

    A lazy geodesic is a geodesic but only the first and the last edge of the geodesic is maintained together with the turn sequence. It cannot be used to test homotopy but it can be used for contractibility.
    """
    
    def __init__(self, Q, geo=None, turn=None, check=False):
        r"""
        INPUT:
            
            - ``Q`` -- the underlying quadsystem
            - ``geo`` -- ``None`` or the walk corresponding to the geodesic
            - ``turn`` -- ``None`` or the turn sequence corresponding to ``geo``
            - ``check`` (boolean, default ``False``) -- whether to perform consistency checks of
          the data

        EXAMPLES::

            sage: from combisurf import OrientedMap, QuadSystem, LazyGeodesic
            sage: from array import array
            sage: m = OrientedMap(vp=[[0, 2, 4, 6], [5, 8, 10, 12], [3, 11, 13, 7, 1, 9]])
            sage: Q = m.quad_system(array('i', [-1, 1, 5]), array('i', [-1, 9]), relabel=True)
            sage: Q
            QuadSystem("(0,4,5,3,1,2,6,7)(~0,~3,~6,~4,~1,~7,~5,~2)", "(0,~2,1,~4)(~0,7,~1,3)(2,~5,4,~6)(~3,5,~7,6)")
            sage: p = LazyGeodesic(Q)
            sage: TestSuite(p).run()
        """
        self._quad_system = Q
        if geo == None or not geo:
            self._first = None
            self._last = None
            self._turn_sequence = deque([])
        elif turn == None:
            if check:
                raise NotImplementedError
            self._first = geo[0]
            self._last = geo[-1]
            self._turn_sequence = deque([])
            h0 = geo[0]
            for index in range(1, len(geo)):
                h1 = geo[index]
                turn_add_at_end(self._turn_sequence, Q.turn_around_vertex(Q._ep(h0), h1), 1)
                h0 = h1
        else:
            if check:
                raise NotImplementedError
            self._first = geo[0]
            self._last = geo[-1]
            self._turn_sequence = deque(turn)
                

    def __eq__(self, other):
        return (self._quad_system == other._quad_system) and (self._first == other._first) and (self._last == other._last) and (self._turn_sequence == other._turn_sequence)

    def is_empty(self):
        return self._first == None
    
    def __repr__(self, *args, **kwds):
        return f"LazyGeodesic starting with \"{self._first}\", ending with \"{self._last}\" and with turns \"{self._turn_sequence}\""

    def length(self):
        r"""
        EXAMPLES::

            sage: from combisurf import OrientedMap, QuadSystem, LazyGeodesic
            sage: from array import array
            sage: m = OrientedMap(vp=[[0, 2, 4, 6], [5, 8, 10, 12], [3, 11, 13, 7, 1, 9]])
            sage: Q = m.quad_system(array('i', [-1, 1, 5]), array('i', [-1, 9]), relabel=True)
            sage: Q
            QuadSystem("(0,4,5,3,1,2,6,7)(~0,~3,~6,~4,~1,~7,~5,~2)", "(0,~2,1,~4)(~0,7,~1,3)(2,~5,4,~6)(~3,5,~7,6)")
            sage: p = LazyGeodesic(Q)
            sage: p.length()
            0
            sage: q = LazyGeodesic(Q, [2, 5, 8, 1])
            sage: q.length()
            4
        """
        if self._first == None:
            return 0
        n = 1
        for elt in self._turn_sequence:
            n += elt[1]
        return n


    def add_edge(self, e):
        r"""
        Add an edge at the end of self and perform simplification to maintain it geodesical.
        """

        Q = self._quad_system
        vp = Q.vertex_permutation(copy=False)
        fp = Q.face_permutation(copy=False)
        d = 4 * self._quad_system()
        if self._first == None:
            self._first = e
            self._last = e
        else:
            pre = self._last
            newturn = Q.turn_around_vertex(Q._ep(pre), e)
            
            if newturn == 0 and not self._turn_sequence: #spur
                self._first = self._last = None
            elif newturn == 0: #spur
                cur = self._last 
                (t, n) = self._turn_sequence.pop()
                if n > 1:
                    self._turn_sequence.append((t, n-1))
                for i in range(d - t):
                    cur = vp[cur]
                self._last = Q._ep(cur)
            elif len(self._turn_sequence) >= 1 and newturn == 1 and self._turn_sequence[-1][0] == 1: # positive bracket of length one
                self._turn_sequence.pop()
                turn_modif_at_end(self._turn_sequence, -1, d)
                self._last = Q.previous_in_face(Q._ep(e))
            elif len(self._turn_sequence) >= 2 and newturn == 1 and self._turn_sequence[-1][0] == 2 and self._turn_sequence[-2][0] == 1:
                # positive bracket of length more than one
                _, n = self._turn_sequence.pop()
                self._turn_sequence.pop()
                turn_modif_at_end(self._turn_sequence, -1, d)
                turn_add_at_end(self._turn_sequence, d - 2, n)
                self._last = Q.previous_in_face(Q._ep(e))
            elif len(self._turn_sequence) >= 1 and newturn == d - 1 and self._turn_sequence[-1][0] == d - 1: # negative bracket of length one
                self._turn_sequence.pop()
                turn_modif_at_end(self._turn_sequence, 1, d)
                self._last = Q._ep(fp[e])
            elif len(self._turn_sequence) >= 2 and newturn == d - 1 and self._turn_sequence[-1][0] == d - 2 and self._turn_sequence[-2][0] == d - 1:
                # negative bracket of length more than one
                _, n = self._turn_sequence.pop()
                self._turn_sequence.pop()
                turn_modif_at_end(self._turn_sequence, 1, d)
                turn_add_at_end(self._turn_sequence, 2, n)
                self._last = Q._ep(fp[e])
            else:
                self._last = e
                turn_add_at_end(self._turn_sequence, newturn, 1)


    def add_edge_left(self, e):
        r"""
        Add an edge at the beginning of self and perform simplification to maintain it geodesical.
        """
        
        Q = self._quad_system
        vp = Q.vertex_permutation(copy=False)
        fp = Q.face_permutation(copy=False)
        d = 4 * self._quad_system()
        if self._first == None:
            self._first = e
            self._last = e
        else:
            pre = self._first
            newturn = Q.turn_around_vertex(Q._ep(e), pre)
            
            if newturn == 0 and not self._turn_sequence: #spur
                self._first = self._last = None
            elif newturn == 0: #spur
                cur = Q._ep(self._first)
                (t, n) = self._turn_sequence.popleft()
                if n > 1:
                    self._turn_sequence.appendleft()
                for i in range(t):
                    cur = vp[cur]
                self._first = cur
            elif len(self._turn_sequence) >= 1 and newturn == 1 and self._turn_sequence[0][0] == 1: # positive bracket of length one
                self._turn_sequence.popleft()
                turn_modif_at_start(self._turn_sequence, -1, d)
                self._first = Q.previous_at_vertex(e)
            elif len(self._turn_sequence) >= 2 and newturn == 1 and self._turn_sequence[0][0] == 2 and self._turn_sequence[1][0] == 1:
                # positive bracket of length more than one
                _, n = self._turn_sequence.popleft()
                self._turn_sequence.popleft()
                turn_modif_at_start(self._turn_sequence, -1, d)
                turn_add_at_start(self._turn_sequence, d - 2, n)
                self._first = Q.previous_at_vertex(e)
            elif len(self._turn_sequence) >= 1 and newturn == d - 1 and self._turn_sequence[0][0] == d - 1: # negative bracket of length one
                self._turn_sequence.popleft()
                turn_modif_at_start(self._turn_sequence, 1, d)
                self._first = vp[e]
            elif len(self._turn_sequence) >= 2 and newturn == d - 1 and self._turn_sequence[0][0] == d - 2 and self._turn_sequence[1][0] == d - 1:
                # negative bracket of length more than one
                _, n = self._turn_sequence.popleft()
                self._turn_sequence.popleft()
                turn_modif_at_start(self._turn_sequence, 1, d)
                turn_add_at_start(self._turn_sequence, 2, n)
                self._first = vp[e]
            else:
                self._first = e
                turn_add_at_start(self._turn_sequence, newturn, 1)


class OrientedMapUniversalCoverStarShapedSubset:
    r"""
    A star shaped space in the universal covering of a quadsystem.

    A star shaped space is a pointed convex set in the universal covering of a quadsystem. It thus contains all geodesics from a point in it to the root. Thus all edges are oriented towards the root.

    """

    def __init__(self, Q, root):
        r"""
        INPUT:

            - ``Q`` -- the quadsystem
            - ``root`` -- the vertex in ``Q`` whose lift is the root of the star shaped space

        """

        self._vertices = [root] # the projection of each vertex of the OrientedMapUniversalCoverStarShapedSubset into the quadsystem
        self._quad_system = Q # the underlying quadsystem
        self._inedges = [{}] # for each vertex a dictionary containing the entering edges
        self._outedges = [[]] # for each vertex the list of (at most 2) outedges
        self._rotate_list = Q._rotate_list

    
    def _add_vertex(self, vertex):
        r"""
        Add a vertex to the star shaped space with no edges. Return the index of this vertex.
        """
        
        self._vertices.append(vertex)
        self._inedges.append({})
        self._outedges.append([])
        return len(self._vertices) - 1

    
    def _add_edge(self, vertex1, vertex2, edge):
        r"""
        Add an edge from vertex1 to vertex2 that project to ``edge``.
        """
        
        Q = self._quad_system
        if not self.contains_edge(vertex1, edge):
            self._outedges[vertex1].append((edge, vertex2))
        if not self.contains_edge(vertex2, Q._ep(edge)):
            self._inedges[vertex2][Q._ep(edge)] = vertex1


    def contains_edge(self, vertex, edge):
        r"""
        Test whether the star shaped space contains the edge ``edge`` at vertex ``vertex``.
        """
        if vertex >= len(self._vertices):
            raise ValueError(f"there is no vertex {vertex} in the OrientedMapUniversalCoverStarShapedSubset")
        result = False
        for elt in self._outedges[vertex]:
            if elt[0] == edge:
                result = True
        return result or (not self._inedges[vertex].get(edge) is None)
            

    def opposite_vertex(self, vertex, edge):
        r"""
        Return the vertex opposite to ``edge`` starting at ``vertex``.
        """
        for elt in self._outedges[vertex]:
            if elt[0] == edge:
                return elt[1]
        for elt in self._inedges[vertex]:
            if elt == edge:
                return self._inedges[vertex][elt]
        raise ValueError(f"there is no edge {edge} in the OrientedMapUniversalCoverStarShapedSubset")

        
    def _rotate(self, vertex, edge, turn):
        r"""
        Rotate around ``vertex`` starting from ``edge`` and starting from ``edge``.
        """
        if self.contains_edge(vertex, edge):
            return self._rotate_list[edge][turn]
        else:
            raise ValueError(f"there is no edge {edge} in the OrientedMapUniversalCoverStarShapedSubset")

    def turn(self, vertex, edge):
        r"""
        Return the smallest turn from ``edge`` to an outedge of ``vertex``
        """
        turn = None
        out_edge = None
        Q = self._quad_system
        d = 4 * Q._genus
        for elt in self._outedges[vertex]:
            newturn = Q.turn_around_vertex(edge, elt[0])
            if newturn > d//2:
                newturn = newturn - d
            if turn == None or (abs(turn) > abs(newturn)):
                turn = newturn
                out_edge = elt[0]
        return turn, out_edge


    def insert_edge(self, vertex, edge):
        r"""
        Insert an edge in the star shaped space and add vertices and edges to maintain it star shaped.
        """
        #There is already a function insert_edge in oriented map. Choose another name.
        if self.contains_edge(vertex, edge):
            return self.opposite_vertex(vertex, edge)
        turn, out_edge = self.turn(vertex, edge)
        opposite_edge = self._quad_system._ep(edge)
        new_vertex = self._add_vertex(opposite_edge%2)
        if turn != None and abs(turn) == 1:
            old_vertex = self.opposite_vertex(vertex, out_edge)
            new_edge = self._rotate_list[self._quad_system._ep(out_edge)][turn]
            self.insert_edge(old_vertex, new_edge)
            square_vertex = self.opposite_vertex(old_vertex, new_edge)
            square_edge = self._rotate(square_vertex, self._quad_system._ep(new_edge), turn)
            self._add_edge(new_vertex, square_vertex, self._quad_system._ep(square_edge))
        self._add_edge(new_vertex, vertex, opposite_edge)
        return new_vertex
