#!/usr/bin/env python3
"""Fenómenos do céu visíveis a olho nu em Portugal continental.

Dados: NASA/JPL (Horizons e Close-Approach Data). Só usa a biblioteca padrão.
"""
import html
import json
import math
import os
import sys
import time
import urllib.parse
import urllib.request
from datetime import date, datetime, timedelta, timezone
from pathlib import Path
from zoneinfo import ZoneInfo

# ---------------- Configuração ----------------
LIMITE_OLHO_NU = 6.0     # céu rural escuro (numa cidade usa 4.0)
LIMITE_BINOCULOS = 8.5
ALTURA_MINIMA = 15       # graus acima do horizonte
EXTINCAO = 0.2           # magnitudes perdidas por massa de ar
LOCAIS = {               # nome: (latitude, longitude, altitude em km)
    "Bragança": (41.81, -6.76, 0.70),
    "Lisboa": (38.72, -9.14, 0.10),
    "Alqueva": (38.20, -7.50, 0.15),
    "Faro": (37.02, -7.93, 0.01),
}
# Os asteroides da cintura principal que podem ficar mais brilhantes
PRINCIPAIS = {
    "1": "Ceres", "2": "Pallas", "3": "Juno", "4": "Vesta", "6": "Hebe",
    "7": "Iris", "8": "Flora", "10": "Hygiea", "15": "Eunomia", "18": "Melpomene",
}
LISBOA = ZoneInfo("Europe/Lisbon")
HORIZONS = "https://ssd.jpl.nasa.gov/api/horizons.api"
CAD = "https://ssd-api.jpl.nasa.gov/cad.api"


def obter(url, params, tentativas=3):
    endereco = url + "?" + urllib.parse.urlencode(params)
    for n in range(tentativas):
        try:
            with urllib.request.urlopen(endereco, timeout=60) as r:
                return r.read().decode("utf-8")
        except OSError:
            if n == tentativas - 1:
                raise
            time.sleep(5 * (n + 1))


def aproximacoes(agora):
    """Asteroides próximos da Terra suficientemente grandes e perto para brilhar."""
    dados = json.loads(obter(CAD, {
        "date-min": (agora - timedelta(days=3)).strftime("%Y-%m-%d"),
        "date-max": (agora + timedelta(days=5)).strftime("%Y-%m-%d"),
        "dist-max": "0.05",
    }))
    if int(dados.get("count", 0)) == 0:
        return {}
    campos = dados["fields"]
    escolhidos = {}
    for linha in dados["data"]:
        o = dict(zip(campos, linha))
        if o["h"] is None:
            continue
        # Magnitude mais otimista: H + 5 log10(r * delta), com r ~ 1 ua
        dist = max(float(o["dist_min"]), 1e-5)
        if float(o["h"]) + 5 * math.log10(dist) <= LIMITE_BINOCULOS + 0.5:
            escolhidos[o["des"]] = o["des"]
    return escolhidos


def ler_efemerides(texto, precisa="mag"):
    """Converte a tabela CSV do Horizons numa lista de instantes."""
    if "$$SOE" not in texto:
        raise ValueError("Horizons sem efemérides: " + texto.strip()[-300:])
    antes, depois = texto.split("$$SOE", 1)
    cabecalho = [c.strip() for c in
                 [l for l in antes.splitlines() if "Date__" in l][-1].split(",")]

    def coluna(prefixo):
        return next(i for i, c in enumerate(cabecalho) if c.startswith(prefixo))

    i_az, i_el = coluna("Azi"), coluna("Elev")
    i_extra = coluna({"mag": "APmag", "cometa": "T-mag"}.get(precisa, "delta"))
    linhas = []
    for linha in depois.split("$$EOE")[0].strip("\r\n").splitlines():
        c = [x.strip() for x in linha.split(",")]
        try:
            extra, az, el = float(c[i_extra]), float(c[i_az]), float(c[i_el])
        except ValueError:
            continue  # valores "n.a."
        linhas.append({
            "t": datetime.strptime(c[0], "%Y-%b-%d %H:%M").replace(tzinfo=timezone.utc),
            "sol": c[1], "lua": c[2], "az": az, "el": el, ("mag" if precisa == "cometa" else precisa): extra,
        })
    return linhas


def efemerides(designacao, local, inicio, horas=48, passo="10 m", planeta=False, grandezas="4,9", tipo=None):
    lat, lon, alt = LOCAIS[local]
    comando = (designacao if planeta else
               f"{designacao};" if designacao.isdigit() else f"DES={designacao};")
    params = {
        "COMMAND": comando, "OBJ_DATA": "NO", "MAKE_EPHEM": "YES",
        "EPHEM_TYPE": "OBSERVER", "CENTER": "coord@399",
        "COORD_TYPE": "GEODETIC", "SITE_COORD": f"{lon},{lat},{alt}",
        "START_TIME": inicio.strftime("%Y-%m-%d %H:%M"),
        "STOP_TIME": (inicio + timedelta(hours=horas)).strftime("%Y-%m-%d %H:%M"),
        "STEP_SIZE": passo, "QUANTITIES": grandezas,
        "ANG_FORMAT": "DEG", "CSV_FORMAT": "YES",
    }
    citados = {k: f"'{v}'" for k, v in params.items()}
    texto = obter(HORIZONS, {"format": "text", **citados})
    return ler_efemerides(texto, precisa=tipo or ("delta" if "20" in grandezas.split(",") else "mag"))


def massa_de_ar(el):  # Kasten & Young (1989)
    return 1 / (math.sin(math.radians(el)) + 0.50572 * (el + 6.07995) ** -1.6364)


def direcao(az):
    return ["N", "NE", "E", "SE", "S", "SO", "O", "NO"][int((az + 22.5) // 45) % 8]


def janelas(linhas):
    """Melhor momento de cada noite em que o objeto é observável."""
    noites = {}
    for l in linhas:
        # Só noite com o Sol abaixo de -12 graus
        if l["sol"] not in ("", "A") or l["el"] < ALTURA_MINIMA:
            continue
        mag = l["mag"] + EXTINCAO * (massa_de_ar(l["el"]) - 1)
        if mag > LIMITE_BINOCULOS:
            continue
        noite = (l["t"].astimezone(LISBOA) - timedelta(hours=12)).date()
        noites.setdefault(noite, []).append({**l, "mag_obs": mag})
    resultado = []
    for lista in noites.values():
        melhor = min(lista, key=lambda x: x["mag_obs"])
        resultado.append({"inicio": lista[0]["t"], "fim": lista[-1]["t"], **melhor})
    return resultado


def calcular(agora):
    erros = []
    objetos = dict(PRINCIPAIS)
    try:
        objetos.update(aproximacoes(agora))
    except Exception as e:
        erros.append(f"Aproximações à Terra: {e}")
    avistamentos = []
    for des, nome in objetos.items():
        for local in LOCAIS:
            try:
                for j in janelas(efemerides(des, local, agora)):
                    avistamentos.append({"nome": nome, "local": local, **j})
            except Exception as e:
                erros.append(f"{nome} ({local}): {e}")
            time.sleep(0.5)  # não sobrecarregar a API da NASA
    avistamentos.sort(key=lambda a: a["mag_obs"])
    return avistamentos, erros


def hora(t):
    return t.astimezone(LISBOA).strftime("%d/%m %H:%M")


def cartao(a):
    lua = " · Lua acima do horizonte" if a["lua"] else ""
    return (
        f"<article><h3>{html.escape(a['nome'])} <small>mag {a['mag_obs']:.1f}</small></h3>"
        f"<p><b>{html.escape(a['local'])}</b>: melhor às {hora(a['t'])}, "
        f"olhar para {direcao(a['az'])}, {a['el']:.0f}° de altura{lua}</p>"
        f"<p>Observável de {hora(a['inicio'])} a {hora(a['fim'])}</p></article>"
    )


# ---------------- Calendário de fenómenos ----------------
# (noite em que começa, nome, meteoros/hora em condições ideais, melhor hora, Lua)
# Fonte: calendários 2026 e 2027 da International Meteor Organization (imo.net)
CHUVAS = [
    ("2026-12-13", "Gemínidas", 150, "das 22h até de madrugada", "boa: Lua em crescente fino"),
    ("2026-12-22", "Úrsidas", 10, "de madrugada", "má: Lua quase cheia"),
    ("2027-01-03", "Quadrântidas", 80, "de madrugada", "boa"),
    ("2027-04-22", "Líridas", 18, "de madrugada", "má"),
    ("2027-05-05", "Eta Aquáridas", 50, "antes do amanhecer (radiante baixo em Portugal)", "boa"),
    ("2027-07-30", "Delta Aquáridas do Sul", 25, "de madrugada", "ver fase da Lua"),
    ("2027-08-12", "Perseidas", 110, "depois da meia-noite", "razoável: pouco tempo sem Lua"),
    ("2027-10-21", "Oriónidas", 20, "de madrugada", "má"),
    ("2027-11-17", "Leónidas", 15, "de madrugada", "má"),
    ("2027-12-14", "Gemínidas", 150, "das 22h até de madrugada", "má: Lua muito brilhante"),
    ("2027-12-22", "Úrsidas", 10, "de madrugada", "boa"),
]
# (data, nome, detalhes). Horas de Lisboa.
ECLIPSES = [
    ("2027-02-06", "Eclipse parcial do Sol", "Pequeno, só no sul do continente. Hora a confirmar."),
    ("2027-02-20", "Eclipse penumbral da Lua", "21:12 a 01:13, máximo às 23:12. Efeito subtil."),
    ("2027-08-02", "Eclipse parcial do Sol (cerca de 92% em Lisboa)", "08:40 a 10:55, máximo às 09:44."),
    ("2028-01-26", "Eclipse anular do Sol", "Cerca das 15:30 às 17:52. Anel só no sul; parcial em Lisboa."),
    ("2029-04-13", "Asteroide Apophis a olho nu", "Noite de 13 de abril, num céu escuro."),
]
CORPOS = {"301": "Lua", "199": "Mercúrio", "299": "Vénus",
          "499": "Marte", "599": "Júpiter", "699": "Saturno"}
DIAS_AGENDA = 30  # antecedência dos encontros entre a Lua e os planetas


def separacao(a, b):
    """Distância angular em graus entre dois pontos (azimute, altura)."""
    h1, h2 = math.radians(a["el"]), math.radians(b["el"])
    c = (math.sin(h1) * math.sin(h2) +
         math.cos(h1) * math.cos(h2) * math.cos(math.radians(a["az"] - b["az"])))
    return math.degrees(math.acos(max(-1.0, min(1.0, c))))


def encontros(posicoes):
    """Aproximações visíveis entre a Lua e os planetas, ou entre planetas."""
    eventos = []
    nomes = list(posicoes)
    for i, n1 in enumerate(nomes):
        for n2 in nomes[i + 1:]:
            limite = 5 if "Lua" in (n1, n2) else 3
            outros = {l["t"]: l for l in posicoes[n2]}
            grupos = []
            for a in posicoes[n1]:
                b = outros.get(a["t"])
                if (b is None or a["sol"] not in ("", "A", "N")
                        or min(a["el"], b["el"]) < 8):
                    continue
                sep = separacao(a, b)
                if sep > limite:
                    continue
                item = (sep, a["t"], a["az"], a["el"])
                if grupos and a["t"] - grupos[-1][-1][1] <= timedelta(days=3):
                    grupos[-1].append(item)
                else:
                    grupos.append([item])
            for g in grupos:
                sep, t, az, el = min(g)
                eventos.append({
                    "quando": t, "dia": (t.astimezone(LISBOA) - timedelta(hours=12)).date(),
                    "nome": f"{n1} junto a {n2}",
                    "texto": f"{hora(t)}, olhar para {direcao(az)}, {el:.0f}° de altura, "
                             f"separação {sep:.1f}°"})
    return eventos


def agenda(agora):
    erros, posicoes = [], {}
    for codigo, nome in CORPOS.items():
        try:
            posicoes[nome] = efemerides(codigo, "Lisboa", agora, 24 * DIAS_AGENDA, "1 h", True)
        except Exception as e:
            erros.append(f"{nome}: {e}")
        time.sleep(0.5)
    eventos = encontros(posicoes)
    # A noite de ontem ainda conta até ao meio-dia de hoje
    hoje = (agora.astimezone(LISBOA) - timedelta(hours=12)).date()
    for d, nome, zhr, quando, lua in CHUVAS:
        eventos.append({"dia": date.fromisoformat(d), "nome": f"Chuva de meteoros: {nome}",
                        "texto": f"Noite de {date.fromisoformat(d):%d/%m}, {quando}. "
                                 f"Até {zhr}/hora em condições ideais. Lua: {lua}."})
    for d, nome, texto in CALENDARIO_COMETAS:
        eventos.append({"dia": date.fromisoformat(d), "nome": nome,
                        "texto": f"A partir de {date.fromisoformat(d):%d/%m/%Y}. {texto}"})
    for d, nome, texto in ECLIPSES:
        eventos.append({"dia": date.fromisoformat(d), "nome": nome,
                        "texto": f"{date.fromisoformat(d):%d/%m/%Y}. {texto}"})
    eventos = sorted((e for e in eventos if e["dia"] >= hoje), key=lambda e: e["dia"])
    if hoje >= date(2027, 11, 1):
        erros.append("O calendário de chuvas e eclipses precisa de ser atualizado.")
    return eventos, erros


def proximos(eventos, agora):
    """Eventos nas próximas 48 h."""
    hoje = (agora.astimezone(LISBOA) - timedelta(hours=12)).date()
    return [e for e in eventos if e["dia"] <= hoje + timedelta(days=2)
            and e.get("quando", agora + timedelta(hours=1)) <= agora + timedelta(hours=48)
            and e.get("quando", agora) >= agora]


# ---------------- Estação Espacial Internacional ----------------
RAIO_TERRA = 6371.0
UA_KM = 149597870.7


def vetor(az, el):
    a, e = math.radians(az), math.radians(el)
    return (math.cos(e) * math.sin(a), math.cos(e) * math.cos(a), math.sin(e))


def iluminada(iss, sol):
    """A ISS está fora da sombra da Terra? (sombra aproximada por um cilindro)"""
    d = iss["delta"] * UA_KM
    x, y, z = (d * c for c in vetor(iss["az"], iss["el"]))
    p = (x, y, z + RAIO_TERRA)  # posição em relação ao centro da Terra
    proj = sum(a * b for a, b in zip(p, vetor(sol["az"], sol["el"])))
    return proj >= 0 or sum(a * a for a in p) - proj ** 2 > RAIO_TERRA ** 2


def passagens(iss, sol):
    """Passagens visíveis: ISS ao Sol, observador no escuro, acima de 10 graus."""
    sois = {l["t"]: l for l in sol}
    grupos = []
    for l in iss:
        s = sois.get(l["t"])
        if s is None or l["el"] < 10 or s["el"] > -6 or not iluminada(l, s):
            continue
        if grupos and l["t"] - grupos[-1][-1]["t"] <= timedelta(minutes=2):
            grupos[-1].append(l)
        else:
            grupos.append([l])
    return [{"inicio": g[0], "fim": g[-1], "topo": max(g, key=lambda x: x["el"])}
            for g in grupos if max(x["el"] for x in g) >= 25]


def estacao_espacial(agora):
    erros, todas = [], []
    for local in LOCAIS:
        try:
            iss = efemerides("-125544", local, agora, 48, "1 m", True, "4,20")
            sol = efemerides("10", local, agora, 48, "1 m", True)
            todas += [{"local": local, **p} for p in passagens(iss, sol)]
        except Exception as e:
            erros.append(f"Estação Espacial ({local}): {e}")
        time.sleep(0.5)
    grupos = []  # a mesma passagem vista de vários locais
    for p in sorted(todas, key=lambda p: p["topo"]["t"]):
        if grupos and p["topo"]["t"] - grupos[-1][0]["topo"]["t"] <= timedelta(minutes=10):
            grupos[-1].append(p)
        else:
            grupos.append([p])
    eventos = []
    for g in grupos:
        t = min(p["inicio"]["t"] for p in g)
        texto = " | ".join(
            f"{p['local']}: {p['inicio']['t'].astimezone(LISBOA):%H:%M} a "
            f"{p['fim']['t'].astimezone(LISBOA):%H:%M}, de {direcao(p['inicio']['az'])} "
            f"para {direcao(p['fim']['az'])}, máximo {p['topo']['el']:.0f}°"
            for p in g)
        eventos.append({
            "quando": t, "dia": (t.astimezone(LISBOA) - timedelta(hours=12)).date(),
            "nome": f"Estação Espacial, {hora(t)}", "texto": texto,
            "notificar": max(p["topo"]["el"] for p in g) >= 40})
    return eventos, erros


# ---------------- Cometas ----------------
# Cometas a seguir (designação do JPL: nome). Acrescenta aqui qualquer cometa novo que fique brilhante.
COMETAS = {"2P": "Cometa Encke", "45P": "Cometa 45P (Honda-Mrkos-Pajdušáková)"}
LIMITE_COMETA_OLHO_NU = 4.5  # os cometas são difusos: parecem mais fracos do que a magnitude indica
# (data de início, nome, detalhes). Previsões de brilho são incertas.
CALENDARIO_COMETAS = [
    ("2027-01-15", "Cometa Encke: janela de observação",
     "De 15 a 25/01, ao anoitecer, para o horizonte oeste. Previsões de brilho entre a magnitude 3,6 e 6: "
     "binóculos em quase todos os cenários, talvez olho nu. Melhor a 23-25/01. Em fevereiro perde-se no brilho do Sol."),
    ("2027-08-15", "Cometa 45P: janela de observação",
     "De meados de agosto ao início de setembro, antes do amanhecer. Previsão entre a magnitude 5 e 8,5: binóculos."),
]


def cometas(agora):
    """Cometas observáveis nas próximas 48 h (visto de Lisboa; a diferença entre locais é pequena)."""
    erros, eventos = [], []
    for des, nome in COMETAS.items():
        try:
            linhas = efemerides(f"DES={des};CAP", "Lisboa", agora, 48, "10 m", True, "4,9", "cometa")
        except Exception as e:
            erros.append(f"{nome}: {e}")
            continue
        finally:
            time.sleep(0.5)
        noites = {}
        for l in linhas:
            if l["sol"] not in ("", "A", "N") or l["el"] < 10:  # permite o crepúsculo náutico
                continue
            mag = l["mag"] + EXTINCAO * (massa_de_ar(l["el"]) - 1)
            if mag <= LIMITE_BINOCULOS:
                noite = (l["t"].astimezone(LISBOA) - timedelta(hours=12)).date()
                noites.setdefault(noite, []).append({**l, "mag_obs": mag})
        for dia, lista in noites.items():
            m = min(lista, key=lambda x: x["mag_obs"])
            olho = m["mag_obs"] <= LIMITE_COMETA_OLHO_NU
            eventos.append({
                "quando": m["t"], "dia": dia, "notificar": olho,
                "nome": f"{nome}, {'visível a olho nu' if olho else 'com binóculos'}",
                "texto": f"{hora(m['t'])}, olhar para {direcao(m['az'])}, {m['el']:.0f}° de altura, "
                         f"magnitude {m['mag_obs']:.1f}. Previsão do JPL; confirma o brilho real em cometas."})
    return eventos, erros


def cartao_evento(e):
    return f"<article><h3>{html.escape(e['nome'])}</h3><p>{html.escape(e['texto'])}</p></article>"


def pagina(avistamentos, eventos, erros, agora):
    nus = [a for a in avistamentos if a["mag_obs"] <= LIMITE_OLHO_NU]
    bino = [a for a in avistamentos if a["mag_obs"] > LIMITE_OLHO_NU]
    vazio_nu = ("Sem resultados, mas os dados estão incompletos." if erros else
                "Nenhum asteroide visível a olho nu nas próximas 48 h. É o normal.")
    aviso = (f"<p class=aviso>⚠️ {len(erros)} consulta(s) falharam. "
             "A lista pode estar incompleta.</p>") if erros else ""
    return f"""<!doctype html>
<html lang="pt-PT"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Céu a Olho Nu</title>
<style>
body{{font-family:system-ui,sans-serif;background:#0b1020;color:#e8ecf8;max-width:600px;margin:auto;padding:16px}}
article{{background:#171f38;border-radius:12px;padding:2px 14px;margin:10px 0}}
small{{color:#ffd166}} .aviso{{background:#5a3b00;padding:10px;border-radius:8px}}
footer{{color:#8d97b5;font-size:.8rem}}
</style></head><body>
<h1>✨ Céu a Olho Nu</h1>
<p>Atualizado em {hora(agora)} · hora de Portugal continental</p>
<p class=aviso id=velho hidden>⚠️ Dados com mais de 36 h. Verifica a atualização diária.</p>
{aviso}
<h2>🔔 Próximas 48 h</h2>
{''.join(map(cartao_evento, proximos(eventos, agora))) or '<p>Sem chuvas, eclipses ou encontros assinalados.</p>'}
<h2>📅 A seguir</h2>
{''.join(cartao_evento(e) for e in eventos if e not in proximos(eventos, agora)) or '<p>Sem eventos.</p>'}
<h2>☄️ Asteroides a olho nu (48 h)</h2>
{''.join(map(cartao, nus)) or f'<p>{vazio_nu}</p>'}
<h2>🔭 Asteroides com binóculos (48 h)</h2>
{''.join(map(cartao, bino)) or '<p>Nada a assinalar.</p>'}
<footer>Dados: NASA/JPL e IMO. Nunca olhes para o Sol sem óculos de eclipse certificados. Olho nu = magnitude ≤ {LIMITE_OLHO_NU} num céu escuro. Não considera nuvens.</footer>
<script>if(Date.now()-{int(agora.timestamp() * 1000)}>36*3600e3)document.getElementById('velho').hidden=false</script>
</body></html>"""


def notificar(titulo, mensagem):
    tema = os.environ.get("NTFY_TOPIC")
    if not tema:
        print("NTFY_TOPIC não definido: notificação não enviada.")
        return
    corpo = {"topic": tema, "title": titulo, "message": mensagem}
    if os.environ.get("SITE_URL"):
        corpo["click"] = os.environ["SITE_URL"]
    pedido = urllib.request.Request(
        "https://ntfy.sh/", data=json.dumps(corpo).encode("utf-8"),
        headers={"Content-Type": "application/json"})
    urllib.request.urlopen(pedido, timeout=30).close()


def mensagem_alerta(avistamentos):
    """Uma linha por asteroide (o local onde se vê melhor)."""
    melhores = {}
    for a in avistamentos:  # já ordenados do mais brilhante para o mais fraco
        if a["mag_obs"] <= LIMITE_OLHO_NU:
            melhores.setdefault(a["nome"], a)
    return "\n".join(
        f"{n}: {hora(a['t'])}, {a['local']}, direção {direcao(a['az'])}, mag {a['mag_obs']:.1f}"
        for n, a in melhores.items())


def main():
    if os.environ.get("TESTAR") == "true":
        notificar("Teste Céu a Olho Nu", "As notificações estão a funcionar.")
    agora = datetime.now(timezone.utc).replace(second=0, microsecond=0)
    avistamentos, erros = calcular(agora)
    eventos, erros_agenda = agenda(agora)
    erros += erros_agenda
    passagens_iss, erros_iss = estacao_espacial(agora)
    erros += erros_iss
    eventos_cometas, erros_cometas = cometas(agora)
    erros += erros_cometas
    eventos = sorted(eventos + passagens_iss + eventos_cometas, key=lambda e: e["dia"])
    for e in passagens_iss:
        print(e["nome"], "|", e["texto"])  # para comparar com a NASA
    Path("site").mkdir(exist_ok=True)
    Path("site/index.html").write_text(pagina(avistamentos, eventos, erros, agora), encoding="utf-8")
    for e in erros:
        print("ERRO:", e, file=sys.stderr)
    linhas = [f"{e['nome']}: {e['texto']}" for e in proximos(eventos, agora)
              if e.get("notificar", True)]
    asteroides = mensagem_alerta(avistamentos)
    if asteroides:
        linhas.append(asteroides)
    if linhas:
        notificar("Fenómenos no céu nas próximas 48 h", "\n".join(linhas))
    elif erros:
        notificar("Céu a Olho Nu: verificar a app", f"{len(erros)} problema(s) hoje.")
    print(f"{len(avistamentos)} janelas de observação, {len(erros)} erros.")


if __name__ == "__main__":
    main()
