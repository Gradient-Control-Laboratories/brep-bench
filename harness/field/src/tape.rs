//! Reads a field file: omega-core's tape (its backend/tape/tape.proto), a protobuf message, read
//! here by hand. A tape is a list of nodes in order, each an axis, a constant, a named input (read
//! at its default), a unary or binary operation on earlier nodes, or a substitution of x, y and z
//! inside an earlier node; and the indices of its outputs, joined by their minimum.

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Un {
    Neg, Abs, Recip, Sqrt, Square, Floor, Ceil, Round, Sin, Cos, Tan, Asin, Acos, Atan, Exp, Ln, Not,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Bin {
    Add, Sub, Mul, Div, Atan2, Min, Max, Compare, Mod, And, Or,
}

#[derive(Clone, Copy, Debug)]
pub enum Node {
    Axis(usize),
    Const(f64),
    Un(Un, usize),
    Bin(Bin, usize, usize),
    /// the node `target`, evaluated with x, y and z replaced by the nodes `xyz`
    Remap { target: usize, xyz: [usize; 3] },
}

pub struct Tape {
    pub nodes: Vec<Node>,
    pub outputs: Vec<usize>,
}

const UN: [Un; 17] = [
    Un::Neg, Un::Abs, Un::Recip, Un::Sqrt, Un::Square, Un::Floor, Un::Ceil, Un::Round, Un::Sin,
    Un::Cos, Un::Tan, Un::Asin, Un::Acos, Un::Atan, Un::Exp, Un::Ln, Un::Not,
];
const BIN: [Bin; 11] = [
    Bin::Add, Bin::Sub, Bin::Mul, Bin::Div, Bin::Atan2, Bin::Min, Bin::Max, Bin::Compare, Bin::Mod,
    Bin::And, Bin::Or,
];

enum Val<'a> {
    Int(u64),
    F64(f64),
    Bytes(&'a [u8]),
    F32,
}

fn varint(b: &[u8], i: &mut usize) -> Result<u64, String> {
    let (mut r, mut s) = (0u64, 0u32);
    loop {
        let c = *b.get(*i).ok_or("the file ends inside a number")?;
        *i += 1;
        r |= ((c & 0x7f) as u64) << s;
        s += 7;
        if c < 0x80 {
            return Ok(r);
        }
        if s > 63 {
            return Err("a number too long".into());
        }
    }
}

fn fields(b: &[u8]) -> Result<Vec<(u64, Val<'_>)>, String> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < b.len() {
        let key = varint(b, &mut i)?;
        let (f, w) = (key >> 3, key & 7);
        let v = match w {
            0 => Val::Int(varint(b, &mut i)?),
            1 => {
                let s = b.get(i..i + 8).ok_or("the file ends inside a double")?;
                i += 8;
                Val::F64(f64::from_le_bytes(s.try_into().unwrap()))
            }
            2 => {
                let n = varint(b, &mut i)? as usize;
                let s = b.get(i..i + n).ok_or("the file ends inside a message")?;
                i += n;
                Val::Bytes(s)
            }
            5 => {
                let s = b.get(i..i + 4).ok_or("the file ends inside a float")?;
                i += 4;
                { let _ = s; Val::F32 }
            }
            _ => return Err(format!("wire type {w}")),
        };
        out.push((f, v));
    }
    Ok(out)
}

fn ints(b: &[u8]) -> Result<[u64; 5], String> {
    let mut m = [0u64; 5];
    for (f, v) in fields(b)? {
        if let (1..=4, Val::Int(x)) = (f, v) {
            m[f as usize] = x;
        }
    }
    Ok(m)
}

pub fn read(data: &[u8]) -> Result<Tape, String> {
    let mut nodes = Vec::new();
    let mut outputs = Vec::new();
    for (f, v) in fields(data)? {
        match (f, v) {
            (2, Val::Bytes(b)) => {
                let fs = fields(b)?;
                let node = match fs.first() {
                    None => Node::Axis(0), // an X axis, the enum's zero, may be written as nothing
                    Some((1, Val::Int(a))) => Node::Axis(*a as usize),
                    Some((2, Val::F64(c))) => Node::Const(*c),
                    Some((3, Val::Bytes(m))) => {
                        let mut d = 0.0;
                        for (g, w) in fields(m)? {
                            if let (2, Val::F64(x)) = (g, w) {
                                d = x;
                            }
                        }
                        Node::Const(d)
                    }
                    Some((4, Val::Bytes(m))) => {
                        let x = ints(m)?;
                        let op = *UN.get(x[1] as usize).ok_or(format!("unary operation {}", x[1]))?;
                        Node::Un(op, x[2] as usize)
                    }
                    Some((5, Val::Bytes(m))) => {
                        let x = ints(m)?;
                        let op = *BIN.get(x[1] as usize).ok_or(format!("binary operation {}", x[1]))?;
                        Node::Bin(op, x[2] as usize, x[3] as usize)
                    }
                    Some((7, Val::Bytes(m))) => {
                        let x = ints(m)?;
                        Node::Remap { target: x[1] as usize, xyz: [x[2] as usize, x[3] as usize, x[4] as usize] }
                    }
                    Some((6, _)) => return Err("a mesh oracle (bvhSdf, vdbSdf or noise), which a field file cannot hold".into()),
                    Some((k, _)) => return Err(format!("node kind {k}")),
                };
                nodes.push(node);
            }
            (3, Val::Bytes(b)) => {
                let mut j = 0;
                while j < b.len() {
                    outputs.push(varint(b, &mut j)? as usize);
                }
            }
            (3, Val::Int(x)) => outputs.push(x as usize),
            _ => {}
        }
    }
    // every argument refers to an earlier node, as the format promises; checked, so evaluation can index freely
    for (i, n) in nodes.iter().enumerate() {
        let ok = match *n {
            Node::Axis(a) => a < 3,
            Node::Const(_) => true,
            Node::Un(_, a) => a < i,
            Node::Bin(_, a, b) => a < i && b < i,
            Node::Remap { target, xyz } => target < i && xyz.iter().all(|&k| k < i),
        };
        if !ok {
            return Err(format!("node {i} refers to a node not before it"));
        }
    }
    if outputs.is_empty() || outputs.iter().any(|&o| o >= nodes.len()) {
        return Err("no outputs, or an output past the nodes".into());
    }
    Ok(Tape { nodes, outputs })
}
