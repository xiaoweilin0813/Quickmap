use crate::util::json_escape;

#[derive(Clone, Debug)]
pub enum J {
    Null,
    Bool(bool),
    Int(i64),
    Num(f64),
    Str(String),
    Arr(Vec<J>),
    Obj(Vec<(String, J)>),
}

pub fn s(x: &str) -> J { J::Str(x.to_string()) }
pub fn opt_s(x: Option<String>) -> J { match x { Some(v) => J::Str(v), None => J::Null } }

impl J {
    pub fn to_string(&self) -> String {
        let mut out = String::new();
        self.write(&mut out);
        out
    }
    fn write(&self, out: &mut String) {
        match self {
            J::Null => out.push_str("null"),
            J::Bool(b) => out.push_str(if *b { "true" } else { "false" }),
            J::Int(i) => out.push_str(&i.to_string()),
            J::Num(f) => {
                if f.is_finite() {
                    let s = format!("{:.6}", f);
                    let t = s.trim_end_matches('0').trim_end_matches('.');
                    out.push_str(if t.is_empty() || t == "-" { "0" } else { t });
                } else { out.push_str("null"); }
            }
            J::Str(x) => { out.push('"'); out.push_str(&json_escape(x)); out.push('"'); }
            J::Arr(a) => {
                out.push('[');
                for (i, v) in a.iter().enumerate() { if i > 0 { out.push(','); } v.write(out); }
                out.push(']');
            }
            J::Obj(o) => {
                out.push('{');
                for (i, (k, v)) in o.iter().enumerate() {
                    if i > 0 { out.push(','); }
                    out.push('"'); out.push_str(&json_escape(k)); out.push_str("\":");
                    v.write(out);
                }
                out.push('}');
            }
        }
    }
}
