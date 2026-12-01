use nom::{
    IResult, Parser,
    branch::alt,
    bytes::complete::tag,
    character::complete::{alpha1, alphanumeric1, multispace0, one_of},
    combinator::{all_consuming, recognize},
    multi::{many0, many0_count},
    number::complete::recognize_float,
    sequence::{pair, preceded, terminated},
};
use std::collections::HashMap;

#[derive(Debug)]
enum MOp {
    Num(f64),
    Var(String),
    Op(char),
}

fn ident(i: &str) -> IResult<&str, &str> {
    recognize(pair(alt((alpha1, tag("_"))), many0_count(alt((alphanumeric1, tag("_")))))).parse(i)
}

fn tokens(i: &str) -> IResult<&str, Vec<MOp>> {
    let tok = alt((
        recognize_float.map_res(|s: &str| s.parse().map(MOp::Num)),
        one_of("+-*/()").map(MOp::Op),
        ident.map(|s| MOp::Var(s.into())),
    ));
    all_consuming(preceded(multispace0, many0(terminated(tok, multispace0)))).parse(i)
}

fn prec(c: char) -> u8 {
    if matches!(c, '*' | '/') { 2 } else { 1 }
}

/// Converts the `MOp`s as a list of tokens into RPN which can be interpreted as stack instructions
fn shunting_yard(toks: Vec<MOp>) -> Result<Vec<MOp>, &'static str> {
    let (mut out, mut ops) = (Vec::with_capacity(toks.len()), Vec::new());
    for t in toks {
        match t {
            MOp::Op('(') => ops.push('('),
            MOp::Op(')') => loop {
                match ops.pop().ok_or("Mismatched parentheses")? {
                    '(' => break,
                    o => out.push(MOp::Op(o)),
                }
            },
            MOp::Op(c) => {
                while let Some(&o) = ops.last() && 
                    o != '(' && 
                    prec(o) >= prec(c) {
                    out.push(MOp::Op(ops.pop().unwrap()));
                }
                ops.push(c);
            }
            _ => out.push(t),
        }
    }
    while let Some(o) = ops.pop() {
        if o == '(' {
            return Err("Mismatched parentheses");
        }
        out.push(MOp::Op(o));
    }
    Ok(out)
}

#[derive(Debug)]
pub struct MExpr(Vec<MOp>);

#[derive(Debug)]
pub enum EvalError {
    UndefinedVar(String),
    Malformed,
}

impl MExpr {
    pub fn parse(s: &str) -> Result<Self, String> {
        match tokens(s) {
            Ok(("", tokens)) => {
                shunting_yard(tokens).map(Self).map_err(|_| "Mismatched parentheses".to_string())
            },
            Ok((remaining, _)) => Err(format!("Expression not fully parsed, remaining: `{}`", remaining)),
            Err(e) => Err(e.to_string()),
        }
    }

    pub fn eval(&self, vars: &HashMap<String, f64>) -> Result<f64, EvalError> {
        let mut st = Vec::with_capacity(8);
        for t in &self.0 {
            let v = match t {
                MOp::Num(n) => *n,
                MOp::Var(name) => *vars.get(name).ok_or_else(|| EvalError::UndefinedVar(name.clone()))?,
                MOp::Op(c) => {
                    let (Some(r), Some(l)) = (st.pop(), st.pop()) else { return Err(EvalError::Malformed) };
                    match c {
                        '+' => l + r,
                        '-' => l - r,
                        '*' => l * r,
                        '/' => l / r,
                        _ => return Err(EvalError::Malformed),
                    }
                }
            };
            st.push(v);
        }
        match st[..] {
            [v] => Ok(v),
            _ => Err(EvalError::Malformed),
        }
    }
}